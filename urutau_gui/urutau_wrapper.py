"""
urutau_wrapper.py — Translates a GUI configuration dict into an Urutau
pipeline (module chain + targets) and runs it.

The configuration dict mirrors exactly what MainWindow._gather_config()
produces / MainWindow._apply_config() consumes, so the same dict can be
saved/loaded as JSON and reused from scripts.
"""

import os

from urutau import Urutau
from urutau.modules import (
    SpatialResampler,
    SpectralResampler,
    DegradeDataFlex,
    CcmLaw,
    SeatonLaw,
    SNMaskWithVar,
    SNMaskWithError,
    SNMaskWithIVar,
    SNMaskMeanStd,
    StarlightOnUrutau,
)
from urutau.modules._dereddening import CalzettiLaw, Fitzpatrick
from urutau.starlight_utils._resolution_match import read_table

DEREDDENING_LAWS = {
    "CCM": CcmLaw,
    "Seaton": SeatonLaw,
    "Calzetti": CalzettiLaw,
    "Fitzpatrick": Fitzpatrick,
}

# label -> (module class, stat-hdu config key or None)
SN_MASK_METHODS = {
    "Variance": (SNMaskWithVar, "hdu var"),
    "Error": (SNMaskWithError, "hdu error"),
    "Inverse Variance": (SNMaskWithIVar, "hdu ivar"),
    "Mean / Std (flux only)": (SNMaskMeanStd, None),
}

# label used in the GUI -> "data type" string understood by resampling/
# resolution modules
STAT_TYPE_MAP = {
    "variance": "variance",
    "error": "error",
    "inverse variance": "inv_variance",
}


def default_config() -> dict:
    """A default configuration matching run_newurutau_bass27_upto8850.py."""
    return {
        "num_threads": 1,
        "num_processors": os.cpu_count() or 1,
        "input": {
            "data_hdu": "DATA",
            "stat_hdu": "STAT",
            "stat_type": "variance",
        },
        "spatial": {"enabled": False, "size": 4},
        "resolution": {
            "enabled": True,
            "input_type": "R", "input_value": 3027.0,
            "output_type": "FWHM", "output_value": 2.51,
        },
        "homogenization": {
            "enabled": False,
            "base_type": "FWHM",       # "FWHM", "sigma" or "R"
            "base_resolution": 2.51,   # number, or a two-column file (rest wavelength, value)
            "target_mode": "max",  # "max" (lambda dependent), "auto" (constant) or "fixed"
            "target_resolution": None,
        },
        "spectral_bin": {"enabled": True, "size": 1.0},
        "dereddening": {"enabled": True, "law": "CCM", "ebv": 0.0, "rv": 3.1},
        "sn_mask": {
            "enabled": True,
            "method": "Variance",
            "window": (5650.0, 5750.0),
            "thresholds": [10, 20],
            "redshift": 0.0,
        },
        "starlight": {
            "enabled": True,
            "path": "./starlight/StarlightChains_v04.amd64_g77-3.4.6-r1_static.exe",
            "grid_file": "./starlight/reference_grid_muse_newMiles.in",
            "num_threads": 52,
            "auto_threads": True,
            "flag_threshold": 10,
            "galaxy_distance": 0.0,
            "redshift": 0.0,
            "normalization_factor": 1.0,
            "flux_unit": "",
            "keep_tmp": False,
            "stellar_norm_light": False,
            "mask_file": "",
            "timeout_mode": "none",
            "timeout_minutes": None,
            "timeout_minimum_minutes": None,
            "timeout_window": 15,
            "timeout_multiplier": 2.0,
            "population_ages": {
                "xyy": (100, 10.1e6), "xyo": (10.1e6, 56.3e6),
                "xiy": (56.3e6, 502.0e6), "xy": (100, 56.3e6),
                "xii": (502.0e6, 795.0e6), "xio": (795.0e6, 2.01e9),
                "xi": (56.3e6, 2.01e9), "xo": (2.01e9, 13e9),
            },
            "sfr_ages": {},
            "ret_mass_ages": {"inter": (10.0, 2.0e9)},
            "fc_exps": {"FC_50": (0.49, 0.51)},
            "bb_temps": {},
        },
        "targets": {"dir": "", "csv": "", "columns": ["target"], "rows": []},
        "output": {
            "save_path_root": "./urutau_output/", "save_config": True, "debug": True,
            "overwrite": True,
        },
    }


REF_WAVE_REMOVED = ("the reference wavelength (Ref. λ) of the spectral resolution was removed: "
                    "R now always means FWHM = λ/R; for R quoted at a reference wavelength use "
                    "FWHM = λ_ref/R instead")


def removed_ref_wave(cfg: dict):
    """Message if a configuration still uses the removed Ref. λ fields, else None."""
    res = cfg.get("resolution", {})
    if res.get("input_ref_wave") is not None or res.get("output_ref_wave") is not None:
        return ("This configuration uses the spectral resolution Ref. λ fields, which were removed: "
                "R now always means FWHM = λ/R; for R quoted at a reference wavelength use FWHM = λ_ref/R.")
    return None


def resolution_spec(kind: str, value, what: str = "data (input)"):
    """
    (unit, value) as used by panel 4 -> a resolution spec ({unit: value}),
    as used by DegradeDataFlex and by the
    "data resolution" / "base resolution" of StarlightOnUrutau. value is a
    number or the path of a text file with two columns (wavelength, value).
    """
    if kind not in ("R", "FWHM", "sigma"):
        raise ValueError(f"Spectral resolution: unknown {what} unit {kind!r} (use R, FWHM or sigma)")
    if value is None:
        raise ValueError(f"Spectral resolution: the {what} resolution value is empty")
    if isinstance(value, str):
        text = value.strip()
        if not text:
            raise ValueError(f"Spectral resolution: the {what} resolution value is empty")
        try:
            value = float(text)
        except ValueError:
            value = text  # a file
    return {kind: value}


def _check_file(spec: dict, kind: str, what: str, check_paths: bool) -> dict:
    value = spec[kind]
    if check_paths and isinstance(value, str):
        if not os.path.isfile(value):
            raise ValueError(f"Spectral resolution: {what} resolution file not found: {value}")
        try:
            read_table(value)
        except ValueError as exc:
            raise ValueError(f"Spectral resolution ({what}): {exc}") from exc
    return spec


def input_resolution(cfg: dict, check_paths: bool = False):
    """Data resolution of the input cube (panel 4), as a StarlightOnUrutau "data resolution" value."""
    res = cfg["resolution"]
    spec = resolution_spec(res["input_type"], res["input_value"])
    return _check_file(spec, res["input_type"], "data (input)", check_paths)


def output_resolution(cfg: dict, check_paths: bool = False):
    """Resolution the data are degraded to (panel 4), as a resolution spec."""
    res = cfg["resolution"]
    spec = resolution_spec(res["output_type"], res["output_value"], what="output")
    return _check_file(spec, res["output_type"], "output", check_paths)


def base_resolution(hm: dict, check_paths: bool = False):
    """
    Base resolution (panel 4) -> the "base resolution" value of
    StarlightOnUrutau: a plain number for a constant FWHM, otherwise
    {unit: value} (value a number or a two-column file: rest wavelength, value).
    """
    kind = hm.get("base_type", "FWHM")
    spec = resolution_spec(kind, hm.get("base_resolution"), what="base")
    _check_file(spec, kind, "base", check_paths)
    value = spec[kind]
    if isinstance(value, float) and value <= 0.:
        raise ValueError("Spectral resolution: the base resolution must be greater than 0")
    if kind == "FWHM" and isinstance(value, float):
        return value
    return spec


def homogenization_data_resolution(cfg: dict, check_paths: bool = False):
    """
    Data resolution for the homogenization: the input resolution of panel 4,
    or, when the data are also degraded, what leaves the degradation (the
    broadest of its input and output at each wavelength: a convolution cannot
    sharpen).
    """
    spec_in = input_resolution(cfg, check_paths)
    res = cfg["resolution"]
    if not res["enabled"]:
        return spec_in
    return {"max": [spec_in, output_resolution(cfg, check_paths)]}


def homogenization_target(hm: dict):
    """Panel 5 target settings -> the "target resolution" value of StarlightOnUrutau."""
    mode = hm.get("target_mode", "max")
    if mode == "fixed":
        if not hm.get("target_resolution"):
            raise ValueError("Resolution homogenization: the fixed common FWHM must be greater than 0")
        return float(hm["target_resolution"])
    if mode not in ("max", "auto"):
        raise ValueError(f"Resolution homogenization: unknown target mode {mode!r}")
    return mode


def target_to_gui(value) -> tuple:
    """Inverse of homogenization_target: (mode, fixed FWHM or None)."""
    if value is None:
        return "max", None
    if isinstance(value, str):
        mode = value.strip().lower()
        if mode in ("max", "auto"):
            return mode, None
        raise ValueError(f"target resolution {value!r} cannot be shown in the GUI")
    return "fixed", float(value)


def data_resolution_to_gui(value, what: str = "data") -> tuple:
    """Inverse of resolution_spec (for scripts loaded into the GUI): (unit, text)."""
    if value is None:
        return "R", ""
    if isinstance(value, (int, float)):
        return "FWHM", f"{value:g}"
    if isinstance(value, dict):
        spec = {str(k).lower(): v for k, v in value.items()}
        if "ref wave" in spec:
            raise ValueError(f"{what} resolution {value!r}: " + REF_WAVE_REMOVED)
        names = {"r": "R", "fwhm": "FWHM", "sigma": "sigma"}
        if len(spec) == 1:
            kind, val = next(iter(spec.items()))
            if kind in names:
                if isinstance(val, (int, float)):
                    return names[kind], f"{val:g}"
                if isinstance(val, str):
                    return names[kind], val
    raise ValueError(f"{what} resolution {value!r} cannot be shown in the GUI (use a number or a file)")


def base_resolution_to_gui(value) -> tuple:
    """Inverse of base_resolution (for scripts loaded into the GUI): (unit, text)."""
    return data_resolution_to_gui(value, what="base")


def build_module_chain(cfg: dict) -> list:
    """
    Returns the enabled processing stages as [(ModuleClass, config_dict), ...],
    in execution order, with HDU names chained exactly like build_pipeline()
    would add them to a live Urutau instance — but without needing one (or
    any target files to exist on disk). Used both by build_pipeline() and by
    the standalone-script exporter.
    """
    chain = []

    data_hdu = cfg["input"]["data_hdu"]
    stat_hdu = cfg["input"]["stat_hdu"]
    stat_type = STAT_TYPE_MAP[cfg["input"]["stat_type"]]

    # --- Spatial resampling -------------------------------------------------
    spatial = cfg["spatial"]
    if spatial["enabled"]:
        size = spatial["size"]
        chain.append((SpatialResampler, {
            "hdu target": data_hdu, "data type": "flux", "resample size": size,
        }))
        chain.append((SpatialResampler, {
            "hdu target": stat_hdu, "data type": stat_type, "resample size": size,
        }))
        data_hdu = f"{data_hdu}_RSP"
        stat_hdu = f"{stat_hdu}_RSP"

    # --- Spectral resolution degradation ------------------------------------
    res = cfg["resolution"]
    if res["enabled"]:
        def _res_cfg(target):
            c = {
                "hdu target": target,
                "input type": res["input_type"], "input value": input_resolution(cfg)[res["input_type"]],
                "output type": res["output_type"], "output value": output_resolution(cfg)[res["output_type"]],
            }
            return c

        data_cfg = _res_cfg(data_hdu)
        data_cfg["data type"] = "flux"
        stat_cfg = _res_cfg(stat_hdu)
        stat_cfg["data type"] = stat_type

        chain.append((DegradeDataFlex, data_cfg))
        chain.append((DegradeDataFlex, stat_cfg))
        data_hdu = f"{data_hdu}_DEGR"
        stat_hdu = f"{stat_hdu}_DEGR"

    # --- Spectral resampling / binning --------------------------------------
    sbin = cfg["spectral_bin"]
    if sbin["enabled"]:
        size = sbin["size"]
        chain.append((SpectralResampler, {
            "hdu target": data_hdu, "data type": "flux", "resample size": size,
        }))
        chain.append((SpectralResampler, {
            "hdu target": stat_hdu, "data type": stat_type, "resample size": size,
        }))
        data_hdu = f"{data_hdu}_BIN"
        stat_hdu = f"{stat_hdu}_BIN"

    # --- Galactic dereddening ------------------------------------------------
    drd = cfg["dereddening"]
    if drd["enabled"]:
        law_cls = DEREDDENING_LAWS[drd["law"]]
        chain.append((law_cls, {
            "hdu flux": data_hdu, "ebv": drd["ebv"], "rv": drd["rv"],
        }))
        data_hdu = "FLUX_DRD"

    # --- Signal-to-noise mask -------------------------------------------------
    sn = cfg["sn_mask"]
    if sn["enabled"]:
        mask_cls, stat_key = SN_MASK_METHODS[sn["method"]]
        sn_cfg = {
            "hdu flux": data_hdu,
            "sn window": tuple(sn["window"]),
            "thresholds": list(sn["thresholds"]),
            "redshift": sn["redshift"],
        }
        if stat_key is not None:
            sn_cfg[stat_key] = stat_hdu
        chain.append((mask_cls, sn_cfg))

    # --- Starlight -------------------------------------------------------------
    sl = cfg["starlight"]
    if sl["enabled"]:
        starlight_cfg = {
            "starlight path": sl["path"],
            "default grid file": sl["grid_file"],
            "hdu flux": data_hdu,
            "number of threads": sl["num_threads"],
            "population ages": sl["population_ages"],
            "galaxy distance": sl["galaxy_distance"],
            "redshift": sl["redshift"],
            "normalization factor": sl["normalization_factor"],
            "flux unit": sl["flux_unit"],
            "keep tmp": sl["keep_tmp"],
            "stellar norm light": sl.get("stellar_norm_light", False),
            "timeout mode": sl.get("timeout_mode", "none"),
            "timeout minutes": sl.get("timeout_minutes"),
            "timeout minimum minutes": sl.get("timeout_minimum_minutes"),
            "timeout window": sl.get("timeout_window", 15),
            "timeout multiplier": sl.get("timeout_multiplier", 2.0),
        }
        hm = cfg.get("homogenization", {})
        if hm.get("enabled"):
            starlight_cfg["homogenize resolution"] = True
            starlight_cfg["data resolution"] = homogenization_data_resolution(cfg)
            starlight_cfg["base resolution"] = base_resolution(hm)
            starlight_cfg["target resolution"] = homogenization_target(hm)
        if sl["sfr_ages"]:
            starlight_cfg["sfr ages"] = sl["sfr_ages"]
        if sl["ret_mass_ages"]:
            starlight_cfg["ret mass ages"] = sl["ret_mass_ages"]
        if sl["fc_exps"]:
            starlight_cfg["fc exps"] = sl["fc_exps"]
        if sl["bb_temps"]:
            starlight_cfg["bb temps"] = sl["bb_temps"]

        if sn["enabled"]:
            _, stat_key = SN_MASK_METHODS[sn["method"]]
            if stat_key is not None:
                starlight_cfg[stat_key] = stat_hdu
            if sl.get("flag_threshold") is not None:
                starlight_cfg["hdu flag"] = f"SN_MASKS_{int(sl['flag_threshold'])}"

        if sl.get("mask_file"):
            starlight_cfg["mask file"] = sl["mask_file"]

        chain.append((StarlightOnUrutau, starlight_cfg))

    return chain


def build_pipeline(cfg: dict) -> Urutau:
    urutau = Urutau(num_threads=int(cfg.get("num_threads", 1)))

    for module_cls, module_cfg in build_module_chain(cfg):
        urutau.add_module(module_cls, module_cfg)

    # --- Targets -----------------------------------------------------------
    targets = cfg["targets"]
    urutau.read_csv(targets_dir=targets["dir"], csv_file=targets["csv"])

    return urutau


def run_pipeline(cfg: dict) -> None:
    """Builds and executes the pipeline described by cfg (blocking call)."""
    urutau = build_pipeline(cfg)
    out = cfg["output"]
    urutau.execute(
        save_path_root=out["save_path_root"],
        save_config=out["save_config"],
        debug=out["debug"],
        overwrite=out.get("overwrite", True),
    )
