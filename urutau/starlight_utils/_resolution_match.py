"""
    Spectral resolution homogenization between the data and the STARLIGHT base.

    Used by StarlightGeneric when "homogenize resolution" is on: before
    STARLIGHT runs, the line-spread function (LSF) of the data and the
    resolution of the base are compared over the fit window, a common
    resolution is chosen, and whichever side is sharper is convolved with a
    Gaussian kernel to reach it.
"""

import hashlib
import math
import os
import uuid

import numpy as np
from scipy import sparse

FWHM_TO_SIGMA = 1. / (2. * math.sqrt(2. * math.log(2.)))  # 1 / 2.3548
# Below this kernel sigma (in pixels) a 3-point kernel with the exact variance
# is used instead of a sampled Gaussian (which would under-broaden).
SUBPIXEL_LIMIT = 0.6


def read_table(value):
    """
        A resolution value that varies with wavelength -> (wave, value),
        sorted by wavelength. value is the path of a text file or an array
        with two columns (wavelength, value). Returns None for a number.
    """
    if isinstance(value, (str, os.PathLike)):
        table = np.loadtxt(value, ndmin=2)
        source = f"resolution file {value}"
    else:
        table = np.asarray(value, dtype=float)
        if table.ndim == 0:
            return None
        source = "resolution array"
    if table.ndim != 2 or table.shape[1] < 2 or table.shape[0] < 1:
        raise ValueError(f"{source} needs two columns: wavelength, value (R, FWHM or sigma)")
    order = np.argsort(table[:, 0])
    return table[order, 0], table[order, 1]


def values_on(wave: np.ndarray, value) -> np.ndarray:
    """
        A resolution value on the wavelengths of wave: value is a number, or
        two columns (wavelength, value) given as a text file or an array,
        interpolated onto wave (edge values outside them), whatever the
        sampling of either.
    """
    wave = np.asarray(wave, dtype=float)
    if not isinstance(value, (str, os.PathLike)) and np.ndim(value) == 1 and np.size(value) == wave.size:
        return np.asarray(value, dtype=float)  # already on wave (internal use; legacy DegradeData arrays)
    table = read_table(value)
    if table is None:
        return np.full_like(wave, float(value), dtype=float)
    return np.interp(wave, table[0], table[1])


def fwhm_array(wave: np.ndarray, spec) -> np.ndarray:
    """
        FWHM (Angstrom) of the data LSF at each wavelength of wave.

        spec can be:
            - a number            -> constant FWHM (Angstrom)
            - {"FWHM": value}     -> FWHM (Angstrom)
            - {"sigma": value}    -> Gaussian sigma (Angstrom)
            - {"R": value}        -> resolving power, FWHM = lambda / R
            - {"poly": [c_n, ..., c_0]} -> FWHM(lambda) = polynomial in lambda
                                     (Angstrom), highest power first
                                     (numpy.polyval convention)

        For FWHM, sigma and R, value is a number (constant), or two
        columns (wavelength, value) given as the path of a text file or as
        an array, interpolated onto wave (edge values outside them).

        {"max": [spec1, spec2, ...]} takes, at each wavelength, the broadest
        of the given specifications (e.g. the input and output of
        DegradeDataFlex, since a convolution cannot sharpen).

        R always means FWHM = lambda / R; for R quoted at a reference
        wavelength use {"FWHM": lambda_ref / R}.

        wave and the returned FWHM are in the same frame (the data frame).
    """
    if spec is None:
        raise ValueError("data resolution is not set")

    if np.isscalar(spec) and not isinstance(spec, str):
        return np.full_like(wave, float(spec), dtype=float)

    if not isinstance(spec, dict):
        raise ValueError(f"invalid data resolution: {spec!r} (use a number or a dict)")

    spec = {str(k).lower(): v for k, v in spec.items()}
    if set(spec) == {"max"}:
        # Broadest of several specifications at each wavelength, e.g. the
        # result of DegradeDataFlex: max(input, output).
        return np.max([fwhm_array(wave, item) for item in spec["max"]], axis=0)
    if "ref wave" in spec:
        raise ValueError('"ref wave" was removed: for R quoted at a reference wavelength '
                         'use {"FWHM": lambda_ref / R}')
    if len(spec) != 1:
        raise ValueError(f"invalid data resolution: {spec!r} (use one of FWHM, sigma, R or poly)")
    kind, value = next(iter(spec.items()))

    def per_pixel(val):
        return values_on(wave, val)

    if kind == "fwhm":
        fwhm = per_pixel(value)
    elif kind == "sigma":
        fwhm = per_pixel(value) / FWHM_TO_SIGMA
    elif kind == "r":
        fwhm = wave / per_pixel(value)
    elif kind == "poly":
        fwhm = np.polyval(np.asarray(value, dtype=float), wave)
    else:
        raise ValueError(f"invalid data resolution type {kind!r} (use FWHM, sigma, R or poly)")

    if np.any(~np.isfinite(fwhm)) or np.any(fwhm <= 0.):
        raise ValueError("data resolution must be positive at all wavelengths")
    return fwhm


def kernel_sigma(target_fwhm: float, fwhm: np.ndarray) -> np.ndarray:
    """Gaussian sigma (Angstrom) that takes fwhm to target_fwhm (0 where fwhm >= target)."""
    diff = np.asarray(target_fwhm, dtype=float) ** 2 - np.asarray(fwhm, dtype=float) ** 2
    return np.sqrt(np.clip(diff, 0., None)) * FWHM_TO_SIGMA


def resolve_spec(spec):
    """
        Resolution spec (see fwhm_array) with every value turned into a
        number or a (wavelength, value) table, so that it can be evaluated at
        any wavelength (fwhm_function) and hashed (spec_key).
    """
    if not isinstance(spec, dict):
        return spec
    out = {}
    for key, value in spec.items():
        k = str(key).lower()
        if k == "max":
            out["max"] = [resolve_spec(item) for item in value]
        elif k in ("fwhm", "sigma", "r"):
            table = read_table(value)
            out[k] = float(value) if table is None else table
        else:
            out[k] = value
    return out


def fwhm_function(spec):
    """
        FWHM(lambda) (Angstrom) of a resolution spec as a function of the
        wavelength, valid at any wavelength: tables are interpolated (edge
        values outside them).
    """
    resolved = resolve_spec(spec)

    def evaluate(wave, item=resolved):
        wave = np.asarray(wave, dtype=float)
        if not isinstance(item, dict):
            return fwhm_array(wave, item)
        if "max" in item:
            return np.max([evaluate(wave, sub) for sub in item["max"]], axis=0)
        values = {k: (np.interp(wave, v[0], v[1]) if isinstance(v, tuple) else v) for k, v in item.items()}
        return fwhm_array(wave, values)

    return evaluate


def spec_key(spec) -> bytes:
    """Stable bytes describing a resolution spec (file contents included), for cache names."""
    resolved = resolve_spec(spec)

    def encode(item):
        if isinstance(item, dict):
            return "{" + ";".join(f"{k}={encode(item[k])}" for k in sorted(item)) + "}"
        if isinstance(item, tuple):
            table = np.round(np.column_stack(item).astype(float), 4)
            return "T" + hashlib.sha1(table.tobytes()).hexdigest()
        if isinstance(item, list):
            return "[" + ",".join(encode(x) for x in item) + "]"
        if isinstance(item, (int, float, np.floating)):
            return repr(round(float(item), 6))
        return repr(item)

    return encode(resolved).encode()


def base_fwhm_on(wave: np.ndarray, spec) -> np.ndarray:
    """
        FWHM (Angstrom, rest frame) of the base spectra at each wavelength of
        wave; spec as in fwhm_array (a number, or {"FWHM"/"sigma"/"R": value}
        with value a number or two columns: wavelength, value).
    """
    return fwhm_function(spec)(wave)


def is_constant_base(spec) -> bool:
    """True when the base resolution is a single constant FWHM (a number or {"FWHM": number})."""
    if np.isscalar(spec) and not isinstance(spec, str):
        return True
    if isinstance(spec, dict) and len(spec) == 1:
        key, value = next(iter(spec.items()))
        return str(key).lower() == "fwhm" and np.isscalar(value) and not isinstance(value, str)
    return False


def kernel_matrix(wave: np.ndarray, sigma: np.ndarray, num_sigma: float = 5.) -> sparse.csr_matrix:
    """
        Sparse matrix K such that K @ spectrum convolves the spectrum with a
        normalized Gaussian of dispersion sigma[i] (Angstrom) centred at each
        wave[i]. Rows with sigma = 0 are the identity. Works for non-uniform
        wave grids.
    """
    wave = np.asarray(wave, dtype=float)
    sigma = np.broadcast_to(np.asarray(sigma, dtype=float), wave.shape)
    # Pixel widths, so that non-uniform grids are handled.
    all_widths = np.gradient(wave) if wave.size > 1 else np.ones_like(wave)

    rows, cols, vals = [], [], []
    for i, (w0, s) in enumerate(zip(wave, sigma)):
        if s <= 0.:
            rows.append(i)
            cols.append(i)
            vals.append(1.)
            continue
        if 0 < i < wave.size - 1:
            d_left, d_right = w0 - wave[i - 1], wave[i + 1] - w0
            if s < SUBPIXEL_LIMIT * min(d_left, d_right):
                # Kernel narrower than a pixel: a sampled Gaussian barely
                # broadens anything. Use 3 points with zero mean and exactly
                # the requested variance s^2 instead.
                a = s ** 2 / (d_left * (d_left + d_right))
                b = s ** 2 / (d_right * (d_left + d_right))
                rows.extend([i, i, i])
                cols.extend([i - 1, i, i + 1])
                vals.extend([a, 1. - a - b, b])
                continue
        lo = np.searchsorted(wave, w0 - num_sigma * s, side="left")
        hi = np.searchsorted(wave, w0 + num_sigma * s, side="right")
        idx = np.arange(lo, hi)
        weights = np.exp(-0.5 * ((wave[idx] - w0) / s) ** 2) * all_widths[idx]
        weights /= weights.sum()
        rows.extend([i] * idx.size)
        cols.extend(idx.tolist())
        vals.extend(weights.tolist())

    return sparse.csr_matrix((vals, (rows, cols)), shape=(wave.size, wave.size))


def choose_target(rest_fwhm: np.ndarray, rest_wave: np.ndarray, base_fwhm,
                  fit_min: float, fit_max: float, target_fwhm=None) -> dict:
    """
        Decide the common resolution (rest frame, Angstrom).

        base_fwhm is the base FWHM on rest_wave (a number if constant).

        target_fwhm:
            - None or "max" (default): wavelength dependent, the broadest of
              the data and of the base at each wavelength,
              target(lambda) = max(data(lambda), base(lambda)). Where the
              data are sharper they are degraded to the base; where the base
              is sharper it is degraded to the data.
            - "auto": constant, the broadest of the base and of the data inside
              the fit window [fit_min, fit_max], rounded up to 0.01 Angstrom.
            - a number: constant, that FWHM.

        The returned "curve" is the target FWHM on rest_wave; "target" and
        "target_min" are its maximum and minimum inside the fit window.
    """
    rest_fwhm = np.asarray(rest_fwhm, dtype=float)
    base_arr = np.broadcast_to(np.asarray(base_fwhm, dtype=float), rest_fwhm.shape)
    window = (rest_wave >= fit_min) & (rest_wave <= fit_max)
    if not window.any():
        window = np.ones_like(rest_wave, dtype=bool)

    data_min = float(np.min(rest_fwhm[window]))
    data_max = float(np.max(rest_fwhm[window]))
    base_min = float(np.min(base_arr[window]))
    base_max = float(np.max(base_arr[window]))

    mode = "max" if target_fwhm is None else target_fwhm
    if isinstance(mode, str):
        mode = mode.strip().lower()
        if mode not in ("max", "auto"):
            raise ValueError(f'invalid target resolution {target_fwhm!r} (use "max", "auto" or a number)')
    else:
        mode = float(mode)

    if mode == "max":
        curve = np.maximum(rest_fwhm, base_arr)
    else:
        target = mode if mode != "auto" else math.ceil(max(base_max, data_max) * 100. - 1e-9) / 100.
        curve = np.full_like(rest_fwhm, target)

    warnings = []
    if np.any(curve[window] < rest_fwhm[window] - 1e-6):
        warnings.append(f"target FWHM {float(np.min(curve[window])):.2f} A is sharper than the data in part of "
                        f"the fit window (data up to {data_max:.2f} A): there the data stay broader than the base")
    if np.any(curve[window] < base_arr[window] - 1e-6):
        warnings.append(f"target FWHM is sharper than the base (up to {base_max:.2f} A) in part of the fit "
                        f"window: the base cannot be sharpened and stays as it is there")

    return {
        "mode": "lambda" if mode == "max" else "constant",
        "curve": curve,
        "target": float(np.max(curve[window])),
        "target_min": float(np.min(curve[window])),
        "base": base_max,
        "base_min": base_min,
        "data_min": data_min,
        "data_max": data_max,
        "degrade_base": bool(np.any(curve > base_arr + 1e-6)),
        "degrade_data": bool(np.any(rest_fwhm[window] < curve[window] - 1e-6)),
        "warnings": warnings,
    }


def is_agn_component(name: str) -> bool:
    """Same name rule urutau uses to separate AGN components from SSPs."""
    n = os.path.basename(name).lower()
    return (n.startswith("agn_fc") or n.startswith("power") or n.startswith("pl_")
            or n.startswith("agn_bb") or n.startswith("bb"))


def read_base_list(base_list_path: str) -> list[str]:
    """File names of the components listed in a STARLIGHT base list file."""
    with open(base_list_path, "r", encoding="utf-8") as handler:
        lines = handler.readlines()
    n_base = int(lines[0].split()[0])
    return [line.split()[0] for line in lines[1:1 + n_base]]


def convolve_base_file(src: str, dst: str, sigma) -> np.ndarray:
    """
        Convolve one base spectrum (ASCII: wavelength, flux [, ...]) with a
        Gaussian of dispersion sigma (A): a number, or a function of the
        wavelength returning sigma at each pixel. Returns the wavelengths.
    """
    with open(src, "r", encoding="utf-8") as handler:
        lines = handler.readlines()

    header, data_lines = [], []
    for line in lines:
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            (header if not data_lines else data_lines).append(line)
            continue
        data_lines.append(line)

    table = np.loadtxt(data_lines, ndmin=2)
    wave, flux = table[:, 0], table[:, 1]
    sig = sigma(wave) if callable(sigma) else np.full_like(wave, float(sigma))
    new_flux = kernel_matrix(wave, sig) @ flux
    table[:, 1] = new_flux
    wave_used = wave.copy()

    with open(dst, "w", encoding="utf-8") as handler:
        handler.writelines(header)
        np.savetxt(handler, table, fmt=["%.2f"] + ["%.8E"] * (table.shape[1] - 1), delimiter="   ")
    return wave_used


def degraded_base_dir(bases_dir: str, base_list_path: str, base_fwhm, target, target_key: bytes = None) -> str:
    """
        Directory with the base spectra degraded from base_fwhm to target
        (rest frame). base_fwhm is a constant FWHM or a base resolution spec
        (see base_fwhm_on, evaluated on each base spectrum's own wavelengths).
        target is:
            - a constant FWHM;
            - a function of the wavelength returning the target FWHM,
              evaluated on each base spectrum's own wavelengths; target_key
              (bytes) must then describe it, for the cache name;
            - a curve (wave, fwhm), interpolated on each base spectrum (edge
              values outside it).
        Where the base is already broader than the target it is left as it
        is. The directory is created next to bases_dir on first use and
        reused afterwards by every run with the same base resolution and
        target. AGN components are copied unchanged. Returns the path with
        a trailing "/".
    """
    bases_dir = os.path.abspath(bases_dir)
    base_name = os.path.basename(os.path.normpath(base_list_path))

    constant_base = is_constant_base(base_fwhm)
    if constant_base:
        base_value = float(base_fwhm if not isinstance(base_fwhm, dict) else next(iter(base_fwhm.values())))
        base_text = f"FWHM = {base_value:.4f} A"

        def base_on(wave):
            return np.full_like(wave, base_value)
    else:
        base_text = f"a wavelength-dependent resolution {base_fwhm!r}"

        def base_on(wave):
            return base_fwhm_on(wave, base_fwhm)

    if np.isscalar(target):
        target = float(target)
        if constant_base:
            out_dir = f"{bases_dir}_urutau_{base_name}_FWHM{base_value:.2f}to{target:.2f}"
        else:
            key = hashlib.sha1(spec_key(base_fwhm) + f"|{target:.4f}".encode()).hexdigest()[:10]
            out_dir = f"{bases_dir}_urutau_{base_name}_LSF{key}"

        def target_on(wave):
            return np.full_like(wave, target)

        description = f"to FWHM = {target:.4f} A (rest frame)"
        save_curve = False
    else:
        if callable(target):
            if target_key is None:
                raise ValueError("degraded_base_dir: a target function needs a target_key")
            target_on = target
        else:
            curve_wave = np.asarray(target[0], dtype=float)
            curve_fwhm = np.round(np.asarray(target[1], dtype=float), 3)  # 0.001 A: stable cache key
            order = np.argsort(curve_wave)
            curve_wave, curve_fwhm = np.round(curve_wave[order], 2), curve_fwhm[order]
            target_key = curve_wave.tobytes() + curve_fwhm.tobytes()

            def target_on(wave):
                return np.interp(wave, curve_wave, curve_fwhm)

        key = hashlib.sha1(spec_key(base_fwhm) + b"|" + target_key).hexdigest()[:10]
        out_dir = f"{bases_dir}_urutau_{base_name}_LSF{key}"
        description = ("to a wavelength-dependent FWHM (rest frame; FWHM(lambda) on the first "
                       "degraded spectrum in URUTAU_TARGET_FWHM.txt)")
        save_curve = True

    def sigma(wave):
        return kernel_sigma(target_on(wave), base_on(wave))

    curve_table = None
    if os.path.isdir(out_dir):
        return os.path.join(out_dir, "")

    tmp_dir = f"{out_dir}.tmp_{uuid.uuid4().hex[:8]}"
    os.makedirs(tmp_dir)
    try:
        for name in read_base_list(base_list_path):
            src = os.path.join(bases_dir, name)
            dst = os.path.join(tmp_dir, name)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            if is_agn_component(name):
                with open(src, "rb") as fin, open(dst, "wb") as fout:
                    fout.write(fin.read())
            else:
                wave_used = convolve_base_file(src, dst, sigma)
                if save_curve and curve_table is None:
                    curve_table = np.column_stack([wave_used, target_on(wave_used)])
        with open(os.path.join(tmp_dir, "URUTAU_RESOLUTION.txt"), "w", encoding="utf-8") as info:
            info.write(f"Base spectra from {bases_dir}\n"
                       f"listed in {base_name}, degraded by urutau from {base_text} "
                       f"{description}.\n"
                       f"AGN components copied unchanged.\n")
        if curve_table is not None:
            np.savetxt(os.path.join(tmp_dir, "URUTAU_TARGET_FWHM.txt"), curve_table, fmt=["%.2f", "%.3f"],
                       header="rest wavelength (A)   target FWHM (A)")
        try:
            os.rename(tmp_dir, out_dir)  # atomic: another thread may have won the race
        except OSError:
            pass
    finally:
        if os.path.isdir(tmp_dir):
            for root, dirs, files in os.walk(tmp_dir, topdown=False):
                for f in files:
                    os.remove(os.path.join(root, f))
                for d in dirs:
                    os.rmdir(os.path.join(root, d))
            os.rmdir(tmp_dir)

    return os.path.join(out_dir, "")
