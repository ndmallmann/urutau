"""
    Tests for the data/base resolution homogenization of the STARLIGHT wrapper.

    Run from the repository root with:
        python -m unittest discover -s tests -v
"""

import os
import shutil
import tempfile
import unittest

import numpy as np
from astropy.io import fits

from urutau.starlight_utils import GridParameters, StarlightGeneric
from urutau.starlight_utils import _resolution_match as rm

C = 1. / (2. * np.sqrt(2. * np.log(2.)))  # FWHM -> sigma


def gaussian_line(wave, center, sigma):
    return 1. - 0.5 * np.exp(-0.5 * ((wave - center) / sigma) ** 2)


def measured_sigma(wave, spec, center):
    depth = 1. - spec
    window = np.abs(wave - center) < 30.
    w, d = wave[window], depth[window]
    mean = np.sum(w * d) / np.sum(d)
    return np.sqrt(np.sum(d * (w - mean) ** 2) / np.sum(d))


class TestResolutionHelpers(unittest.TestCase):

    def test_fwhm_array_forms(self):
        wave = np.array([5000., 6000., 7000.])
        np.testing.assert_allclose(rm.fwhm_array(wave, 2.5), [2.5, 2.5, 2.5])
        np.testing.assert_allclose(rm.fwhm_array(wave, {"R": 2000}), wave / 2000.)
        np.testing.assert_allclose(rm.fwhm_array(wave, {"sigma": 1.}), [1. / C] * 3)
        np.testing.assert_allclose(rm.fwhm_array(wave, {"poly": [1e-4, 0.]}), wave * 1e-4)
        with self.assertRaises(ValueError):
            rm.fwhm_array(wave, {"FWHM": [1., 2.]})
        with self.assertRaises(ValueError):
            rm.fwhm_array(wave, {"foo": 1.})

    def test_fwhm_from_file_and_no_ref_wave(self):
        wave = np.array([5000., 6000., 7000.])
        with self.assertRaises(ValueError):  # "ref wave" was removed
            rm.fwhm_array(wave, {"R": 2000, "ref wave": 5500.})
        with tempfile.TemporaryDirectory() as tmp:
            # Only two columns (wavelength, value) are accepted.
            one = os.path.join(tmp, "one.txt")
            np.savetxt(one, [2.0, 2.2, 2.4])
            with self.assertRaises(ValueError):
                rm.fwhm_array(wave, {"FWHM": one})
            with self.assertRaises(ValueError):
                rm.fwhm_function({"FWHM": [2.0, 2.2, 2.4]})(wave)
            two = os.path.join(tmp, "two.txt")
            np.savetxt(two, np.column_stack([[4000., 8000.], [1000., 3000.]]))
            np.testing.assert_allclose(rm.fwhm_array(wave, {"R": two}), wave / [1500., 2000., 2500.])
            # Same as an (N, 2) array, through either entry point.
            table = np.column_stack([[4000., 8000.], [1000., 3000.]])
            np.testing.assert_allclose(rm.fwhm_function({"R": table})(wave), wave / [1500., 2000., 2500.])
            np.testing.assert_allclose(rm.fwhm_function({"R": two})(wave), wave / [1500., 2000., 2500.])

    def test_table_interpolated_onto_any_sampling(self):
        # A coarse table onto a fine grid, and a fine table onto a coarse grid.
        coarse = np.column_stack([[4000., 6000., 8000.], [2.0, 3.0, 4.0]])
        fine_wave = np.arange(4000., 8000.01, 0.5)
        np.testing.assert_allclose(rm.fwhm_function({"FWHM": coarse})(fine_wave), 2.0 + (fine_wave - 4000.) / 2000.)
        fine = np.column_stack([fine_wave, 2.0 + (fine_wave - 4000.) / 2000.])
        np.testing.assert_allclose(rm.fwhm_function({"FWHM": fine})([4500., 7000.]), [2.25, 3.5])
        # Edge values outside the table.
        np.testing.assert_allclose(rm.fwhm_function({"FWHM": coarse})([3000., 9000.]), [2.0, 4.0])

    def test_kernel_adds_in_quadrature(self):
        wave = np.arange(4000., 6000., 0.9)
        line = gaussian_line(wave, 5000., 1.0)
        kernel = rm.kernel_matrix(wave, np.full_like(wave, 1.5))
        conv = kernel @ line
        self.assertAlmostEqual(measured_sigma(wave, conv, 5000.), np.hypot(1.0, 1.5), places=2)
        # Flux conservation on a flat spectrum (away from the edges).
        flat = kernel @ np.ones_like(wave)
        np.testing.assert_allclose(flat[20:-20], 1., atol=1e-12)

    def test_kernel_identity_where_sigma_zero(self):
        wave = np.arange(10.)
        kernel = rm.kernel_matrix(wave, np.zeros_like(wave))
        np.testing.assert_allclose(kernel.toarray(), np.eye(10))

    def test_choose_target(self):
        wave = np.arange(4800., 8801., 1.)
        fwhm = 5.866e-8 * wave ** 2 - 9.187e-4 * wave + 6.040  # MUSE-like LSF, 2.44-2.98 A
        info = rm.choose_target(fwhm, wave, 2.51, 4800., 8800., "auto")
        self.assertEqual(info["mode"], "constant")
        self.assertAlmostEqual(info["target"], np.ceil(fwhm.max() * 100) / 100)
        self.assertTrue(info["degrade_base"])
        self.assertTrue(info["degrade_data"])
        self.assertEqual(info["warnings"], [])

        # Data sharper than the base everywhere: only the data are degraded.
        info = rm.choose_target(np.full_like(wave, 1.5), wave, 2.51, 4800., 8800., "auto")
        self.assertEqual(info["target"], 2.51)
        self.assertFalse(info["degrade_base"])
        self.assertTrue(info["degrade_data"])

        # Forced target sharper than the data: warning.
        info = rm.choose_target(fwhm, wave, 2.51, 4800., 8800., target_fwhm=2.6)
        self.assertEqual(info["target"], 2.6)
        self.assertEqual(len(info["warnings"]), 1)

        with self.assertRaises(ValueError):
            rm.choose_target(fwhm, wave, 2.51, 4800., 8800., "foo")

    def test_choose_target_lambda(self):
        wave = np.arange(4800., 8801., 1.)
        fwhm = 5.866e-8 * wave ** 2 - 9.187e-4 * wave + 6.040
        for target in (None, "max"):
            info = rm.choose_target(fwhm, wave, 2.51, 4800., 8800., target)
            self.assertEqual(info["mode"], "lambda")
            np.testing.assert_allclose(info["curve"], np.maximum(fwhm, 2.51))
            self.assertAlmostEqual(info["target"], fwhm.max())
            self.assertAlmostEqual(info["target_min"], 2.51)
            self.assertTrue(info["degrade_base"] and info["degrade_data"])
            self.assertEqual(info["warnings"], [])
        # Data broader than the base everywhere: the data are left alone.
        info = rm.choose_target(np.full_like(wave, 3.), wave, 2.51, 4800., 8800.)
        self.assertTrue(info["degrade_base"])
        self.assertFalse(info["degrade_data"])

    def test_max_of_specs(self):
        wave = np.array([4000., 6000., 9000.])
        # DegradeDataFlex R=3000 -> FWHM 2.5: input wins in the red.
        np.testing.assert_allclose(rm.fwhm_array(wave, {"max": [{"R": 3000}, {"FWHM": 2.5}]}),
                                   [2.5, 2.5, 3.0])


class TestBaseDegradation(unittest.TestCase):

    def test_degraded_base_dir(self):
        with tempfile.TemporaryDirectory() as tmp:
            bases = os.path.join(tmp, "Bases")
            os.makedirs(bases)
            wave = np.arange(3000., 9000., 1.)
            np.savetxt(os.path.join(bases, "ssp1.dat"), np.column_stack([wave, gaussian_line(wave, 5000., 2.51 * C)]))
            np.savetxt(os.path.join(bases, "agn_FC_0.5.dat"), np.column_stack([wave, wave ** -0.5]))
            base_list = os.path.join(tmp, "BaseTest")
            with open(base_list, "w", encoding="utf-8") as f:
                f.write("2 [NBASE]\n")
                f.write("ssp1.dat 1.00E+09 0.02 ssp1 1.0 0 0\n")
                f.write("agn_FC_0.5.dat 1.00E+00 0.0 agn_FC_0.5 1.0 0 0\n")

            out = rm.degraded_base_dir(bases, base_list, 2.51, 3.0)
            self.assertTrue(out.endswith("/") and os.path.isdir(out))
            self.assertIn("FWHM2.51to3.00", out)

            ssp = np.loadtxt(os.path.join(out, "ssp1.dat"))
            self.assertAlmostEqual(measured_sigma(ssp[:, 0], ssp[:, 1], 5000.), 3.0 * C, places=2)
            agn_in = np.loadtxt(os.path.join(bases, "agn_FC_0.5.dat"))
            agn_out = np.loadtxt(os.path.join(out, "agn_FC_0.5.dat"))
            np.testing.assert_array_equal(agn_in, agn_out)

            # Wavelength-dependent target: 2.51 A below 5000 A, 3.5 A above.
            curve_wave = np.arange(3000., 9000., 1.)
            curve = np.where(curve_wave < 5000., 2.51, 3.5)
            out_l = rm.degraded_base_dir(bases, base_list, 2.51, (curve_wave, curve))
            self.assertIn("_LSF", out_l)
            self.assertTrue(os.path.isfile(os.path.join(out_l, "URUTAU_TARGET_FWHM.txt")))
            np.savetxt(os.path.join(bases, "ssp1.dat"), np.column_stack(
                [wave, gaussian_line(wave, 4000., 2.51 * C) + gaussian_line(wave, 7000., 2.51 * C) - 1.]))
            shutil.rmtree(out_l)
            out_l = rm.degraded_base_dir(bases, base_list, 2.51, (curve_wave, curve))
            ssp = np.loadtxt(os.path.join(out_l, "ssp1.dat"))
            self.assertAlmostEqual(measured_sigma(ssp[:, 0], ssp[:, 1], 4000.), 2.51 * C, places=2)
            self.assertAlmostEqual(measured_sigma(ssp[:, 0], ssp[:, 1], 7000.), 3.5 * C, places=2)
            self.assertEqual(rm.degraded_base_dir(bases, base_list, 2.51, (curve_wave, curve)), out_l)

            # Second call reuses the cached directory.
            mtime = os.path.getmtime(os.path.join(out, "ssp1.dat"))
            self.assertEqual(rm.degraded_base_dir(bases, base_list, 2.51, 3.0), out)
            self.assertEqual(os.path.getmtime(os.path.join(out, "ssp1.dat")), mtime)


class TestVariableBase(unittest.TestCase):

    def test_base_fwhm_on(self):
        wave = np.array([4000., 6000., 8000.])
        np.testing.assert_allclose(rm.base_fwhm_on(wave, 2.51), [2.51] * 3)
        np.testing.assert_allclose(rm.base_fwhm_on(wave, {"R": 2000}), wave / 2000.)
        with tempfile.TemporaryDirectory() as tmp:
            two = os.path.join(tmp, "base_lsf.txt")
            np.savetxt(two, [[3000., 2.0], [9000., 4.0]])
            np.testing.assert_allclose(rm.base_fwhm_on(wave, {"FWHM": two}), [2.333333, 3.0, 3.666667], rtol=1e-5)
            one = os.path.join(tmp, "one.txt")
            np.savetxt(one, [2.0, 3.0, 4.0])
            with self.assertRaises(ValueError):
                rm.base_fwhm_on(wave, {"FWHM": one})
        with self.assertRaises(ValueError):
            rm.base_fwhm_on(wave, {"FWHM": [2., 3., 4.]})
        self.assertTrue(rm.is_constant_base(2.51))
        self.assertTrue(rm.is_constant_base({"FWHM": 2.51}))
        self.assertFalse(rm.is_constant_base({"R": 2000}))

    def test_choose_target_variable_base(self):
        wave = np.linspace(4000., 8000., 401)
        data = np.full_like(wave, 3.0)
        base = wave / 2000.  # 2.0 -> 4.0 A
        info = rm.choose_target(data, wave, base, 4000., 8000.)
        np.testing.assert_allclose(info["curve"], np.maximum(data, base))
        self.assertAlmostEqual(info["base_min"], 2.0)
        self.assertAlmostEqual(info["base"], 4.0)
        self.assertTrue(info["degrade_base"] and info["degrade_data"])
        self.assertEqual(rm.choose_target(data, wave, base, 4000., 8000., "auto")["target"], 4.0)

    def test_degraded_base_dir_variable_base(self):
        with tempfile.TemporaryDirectory() as tmp:
            bases = os.path.join(tmp, "Bases")
            os.makedirs(bases)
            wave = np.arange(3000., 9000., 1.)
            # Base with constant R = 2000: FWHM 2.0 A at 4000 A, 3.5 A at 7000 A.
            np.savetxt(os.path.join(bases, "ssp1.dat"), np.column_stack(
                [wave, gaussian_line(wave, 4000., 2.0 * C) + gaussian_line(wave, 7000., 3.5 * C) - 1.]))
            base_list = os.path.join(tmp, "BaseTest")
            with open(base_list, "w", encoding="utf-8") as f:
                f.write("1 [NBASE]\n")
                f.write("ssp1.dat 1.00E+09 0.02 ssp1 1.0 0 0\n")
            out = rm.degraded_base_dir(bases, base_list, {"R": 2000.}, 3.0)
            self.assertIn("_LSF", out)
            ssp = np.loadtxt(os.path.join(out, "ssp1.dat"))
            self.assertAlmostEqual(measured_sigma(ssp[:, 0], ssp[:, 1], 4000.), 3.0 * C, places=2)
            # Already broader than the target at 7000 A: left as it is.
            self.assertAlmostEqual(measured_sigma(ssp[:, 0], ssp[:, 1], 7000.), 3.5 * C, places=2)
            # A different base resolution gets a different cache dir.
            self.assertNotEqual(rm.degraded_base_dir(bases, base_list, {"R": 2500.}, 3.0), out)
            self.assertNotEqual(rm.degraded_base_dir(bases, base_list, 2.0, 3.0), out)


class TestWrapperHomogenization(unittest.TestCase):

    def _wrapper(self, tmp, **res):
        wrapper = StarlightGeneric(os.path.join(tmp, "starlight.exe"), "FLUX", 1)
        wrapper._homogenize_resolution = True
        wrapper._data_resolution = res.get("data", {"R": 2000.})
        wrapper._base_resolution = res.get("base", 2.51)
        wrapper._target_resolution = res.get("target")
        wrapper._redshift = 0.01
        wrapper._filepath = wrapper._filepath if hasattr(wrapper, "_filepath") else None
        from pathlib import Path
        wrapper._filepath = Path("test_cube.fits")
        return wrapper

    def _cube(self):
        wave_obs = np.arange(4700., 9300., 1.25)
        data = np.ones((wave_obs.size, 2, 2))
        hdu = fits.ImageHDU(data=data, name="FLUX")
        hdu.header["CRPIX3"] = 1
        hdu.header["CRVAL3"] = wave_obs[0]
        hdu.header["CD3_3"] = 1.25
        return fits.HDUList([fits.PrimaryHDU(), hdu]), wave_obs

    def test_prepare_resolution(self):
        with tempfile.TemporaryDirectory() as tmp:
            bases = os.path.join(tmp, "Bases")
            os.makedirs(bases)
            wave = np.arange(3000., 9500., 1.)
            np.savetxt(os.path.join(bases, "ssp1.dat"), np.column_stack([wave, np.ones_like(wave)]))
            with open(os.path.join(tmp, "BaseTest"), "w", encoding="utf-8") as f:
                f.write("1 [NBASE]\nssp1.dat 1.00E+09 0.02 ssp1 1.0 0 0\n")

            grid = GridParameters(bases_dir=bases + "/", master_base_file="BaseTest",
                                  olsyn_ini=4800., olsyn_fin=8800.)
            cube, wave_obs = self._cube()

            # R = 2000: FWHM_obs = lambda/2000, up to 8800*1.01/2000 = 4.44 A
            # observed -> 4.40 A in the rest frame at 8800 A.
            wrapper = self._wrapper(tmp, target="auto")
            new_grid = wrapper._prepare_resolution(cube, grid)
            info = wrapper._res_info
            self.assertAlmostEqual(info["data_max"], 8800. * 1.01 / 2000. / 1.01, delta=0.01)
            self.assertAlmostEqual(info["target"], np.ceil(info["data_max"] * 100) / 100)
            self.assertTrue(info["degrade_base"] and info["degrade_data"])
            self.assertNotEqual(new_grid.bases_dir, grid.bases_dir)
            self.assertEqual(grid.bases_dir, bases + "/")  # original parameters untouched
            self.assertIsNotNone(wrapper._res_kernel)

            # The data kernel brings a line at the cube resolution to the target.
            rest = wave_obs / 1.01
            fwhm_rest = (wave_obs / 2000.) / 1.01
            i = np.argmin(np.abs(rest - 5500.))
            line = gaussian_line(rest, rest[i], fwhm_rest[i] * C)
            out = wrapper._res_kernel @ line
            self.assertAlmostEqual(measured_sigma(rest, out, rest[i]), info["target"] * C, delta=0.02)

            # Default (lambda dependent): the data are degraded only where they are
            # sharper than the base (R = 2000 is sharper than 2.51 A below ~5070 A).
            wrapper._target_resolution = None
            wrapper._prepare_resolution(cube, grid)
            info = wrapper._res_info
            self.assertEqual(info["mode"], "lambda")
            np.testing.assert_allclose(info["curve"], np.maximum(fwhm_rest, 2.51))
            for w0, expected in ((5500., fwhm_rest), (4900., None)):
                i = np.argmin(np.abs(rest - w0))
                line = gaussian_line(rest, rest[i], fwhm_rest[i] * C)
                out = wrapper._res_kernel @ line
                want = max(fwhm_rest[i], 2.51) * C
                self.assertAlmostEqual(measured_sigma(rest, out, rest[i]), want, delta=0.02)

            # Wavelength-dependent base (constant R = 2400, two-column file in FWHM):
            # curve = max(data, base) with the base evaluated on the rest grid.
            base_file = os.path.join(tmp, "base_fwhm.txt")
            np.savetxt(base_file, np.column_stack([wave, wave / 2400.]))
            for base_spec in ({"R": 2400.}, {"FWHM": base_file}):
                wrapper._base_resolution = base_spec
                new_grid = wrapper._prepare_resolution(cube, grid)
                info = wrapper._res_info
                np.testing.assert_allclose(info["curve"], np.maximum(fwhm_rest, rest / 2400.), rtol=1e-6)
                self.assertAlmostEqual(info["base_min"], 4800. / 2400., delta=0.01)
                self.assertIn("_LSF", new_grid.bases_dir)
            wrapper._base_resolution = 2.51

            # Option off: nothing happens.
            wrapper._homogenize_resolution = False
            self.assertIs(wrapper._prepare_resolution(cube, grid), grid)
            self.assertIsNone(wrapper._res_kernel)
            self.assertIsNone(wrapper._res_info)

            # Missing settings are reported before running.
            wrapper._homogenize_resolution = True
            wrapper._base_resolution = None
            with self.assertRaises(ValueError):
                wrapper._prepare_resolution(cube, grid)


class TestSampleWideBase(unittest.TestCase):

    def _setup(self, tmp):
        bases = os.path.join(tmp, "Bases")
        os.makedirs(bases)
        wave = np.arange(3000., 9500., 1.)
        np.savetxt(os.path.join(bases, "ssp1.dat"), np.column_stack(
            [wave, gaussian_line(wave, 5000., 2.51 * C) + gaussian_line(wave, 8000., 2.51 * C) - 1.]))
        with open(os.path.join(tmp, "BaseTest"), "w", encoding="utf-8") as f:
            f.write("1 [NBASE]\nssp1.dat 1.00E+09 0.02 ssp1 1.0 0 0\n")
        grid = GridParameters(bases_dir=bases + "/", master_base_file="BaseTest",
                              olsyn_ini=4800., olsyn_fin=8800.)
        return grid

    def _wrapper(self, tmp, z, data):
        wrapper = TestWrapperHomogenization._wrapper(None, tmp, data=data)
        wrapper._redshift = z
        return wrapper

    def test_no_redshift_dependence(self):
        with tempfile.TemporaryDirectory() as tmp:
            grid = self._setup(tmp)
            lsf = os.path.join(tmp, "lsf.txt")  # broader in the blue, sharper in the red
            np.savetxt(lsf, [[4500., 3.2], [9500., 2.2]])
            dirs = []
            for z in (0.005, 0.04):
                cube, _ = TestWrapperHomogenization._cube(None)
                wrapper = self._wrapper(tmp, z, {"FWHM": lsf})
                new_grid = wrapper._prepare_resolution(cube, grid)
                info = wrapper._res_info
                rest = wrapper._redshifted_wave_array(cube["FLUX"].header, cube["FLUX"].data.shape[0])
                # No 1+z: the FWHM is read at the rest wavelength as given.
                np.testing.assert_allclose(info["curve"],
                                           np.maximum(np.interp(rest, [4500., 9500.], [3.2, 2.2]), 2.51))
                dirs.append(new_grid.bases_dir)
            self.assertEqual(dirs[0], dirs[1])  # one base copy for the whole sample
            ssp = np.loadtxt(os.path.join(dirs[0], "ssp1.dat"))
            # 5000 A: data 3.1 A -> base follows them; 8000 A: data 2.5 < 2.51 -> base unchanged.
            self.assertAlmostEqual(measured_sigma(ssp[:, 0], ssp[:, 1], 5000.), 3.1 * C, places=2)
            self.assertAlmostEqual(measured_sigma(ssp[:, 0], ssp[:, 1], 8000.), 2.51 * C, places=2)
            curve = np.loadtxt(os.path.join(dirs[0], "URUTAU_TARGET_FWHM.txt"))
            self.assertAlmostEqual(np.interp(5000., curve[:, 0], curve[:, 1]), 3.1, places=3)

    def test_homogenized_extensions(self):
        with tempfile.TemporaryDirectory() as tmp:
            grid = self._setup(tmp)
            cube, _ = TestWrapperHomogenization._cube(None)
            flux = cube["FLUX"].data
            flux[100, 0, 0] = np.nan
            wrapper = self._wrapper(tmp, 0.01, {"R": 2000.})
            wrapper._prepare_resolution(cube, grid)
            self.assertIsNotNone(wrapper._res_kernel)
            out = wrapper._convolve_cube(flux, chunk=3)
            self.assertTrue(np.isnan(out[100, 0, 0]))
            spec = np.nan_to_num(flux[:, 0, 0])
            expected = wrapper._res_kernel @ spec
            good = np.isfinite(out[:, 0, 0])
            np.testing.assert_allclose(out[good, 0, 0], expected[good], rtol=1e-5)
            np.testing.assert_allclose(out[:, 1, 1], wrapper._res_kernel @ flux[:, 1, 1], rtol=1e-5)

            wrapper._res_cubes = (out, out, cube["FLUX"].header)
            wrapper._hdu_list = fits.HDUList()
            wrapper._add_homogenized_hdus()
            names = [h.header["EXTNAME"] for h in wrapper._hdu_list]
            self.assertEqual(names, ["FLXHOMOG", "ERRHOMOG"])
            self.assertEqual(wrapper._hdu_list[0].header["CRVAL3"], cube["FLUX"].header["CRVAL3"])
            self.assertEqual(wrapper._hdu_list[0].data.shape, flux.shape)


class TestGuiResolutionConfig(unittest.TestCase):

    def test_shared_input_resolution(self):
        from urutau_gui.urutau_wrapper import (default_config, homogenization_data_resolution,
                                               data_resolution_to_gui, build_module_chain)
        from urutau.modules import DegradeDataFlex
        from urutau.modules._starlight import StarlightOnUrutau
        cfg = default_config()
        cfg["homogenization"]["enabled"] = True
        # Degradation on (default: R 3027 -> FWHM 2.51): max(input, output) at each wavelength.
        self.assertEqual(homogenization_data_resolution(cfg), {"max": [{"R": 3027.}, {"FWHM": 2.51}]})
        cfg["resolution"].update(output_type="R", output_value=1500.)
        self.assertEqual(homogenization_data_resolution(cfg)["max"][1], {"R": 1500.})
        # Degradation off: the input resolution (number or file).
        cfg["resolution"]["enabled"] = False
        self.assertEqual(homogenization_data_resolution(cfg), {"R": 3027.})
        cfg["resolution"].update(input_type="FWHM", input_value="lsf.txt")
        self.assertEqual(homogenization_data_resolution(cfg), {"FWHM": "lsf.txt"})
        with self.assertRaises(ValueError):
            homogenization_data_resolution(cfg, check_paths=True)
        cfg["resolution"]["input_value"] = ""
        with self.assertRaises(ValueError):
            homogenization_data_resolution(cfg)
        # Round trip to the GUI fields.
        self.assertEqual(data_resolution_to_gui({"R": 3027.}), ("R", "3027"))
        self.assertEqual(data_resolution_to_gui({"FWHM": "lsf.txt"}), ("FWHM", "lsf.txt"))
        with self.assertRaises(ValueError):
            data_resolution_to_gui({"R": 3027., "ref wave": 5500.})
        from urutau_gui.urutau_wrapper import removed_ref_wave
        self.assertIsNone(removed_ref_wave(default_config()))
        self.assertIn("Ref. λ", removed_ref_wave({"resolution": {"input_ref_wave": 5500.}}))
        # Module chain: the same input feeds DegradeDataFlex and the homogenization.
        cfg["resolution"].update(enabled=True, input_type="R", input_value="3027")
        chain = build_module_chain(cfg)
        degr = [c for m, c in chain if m is DegradeDataFlex][0]
        self.assertEqual(degr["input value"], 3027.)
        sl = [c for m, c in chain if m is StarlightOnUrutau][0]
        self.assertTrue(sl["homogenize resolution"])
        self.assertEqual(sl["data resolution"]["max"][0], {"R": 3027.})
        self.assertEqual(sl["base resolution"], 2.51)
        self.assertEqual(sl["target resolution"], "max")
        cfg["homogenization"].update(target_mode="fixed", target_resolution=3.0)
        sl = [c for m, c in build_module_chain(cfg) if m is StarlightOnUrutau][0]
        self.assertEqual(sl["target resolution"], 3.0)
        cfg["homogenization"].update(target_mode="fixed", target_resolution=None)
        with self.assertRaises(ValueError):
            build_module_chain(cfg)


class TestDegradeDataFlexFile(unittest.TestCase):

    def test_input_value_from_file(self):
        from urutau.modules import DegradeDataFlex
        module = DegradeDataFlex()
        wave = np.array([5000., 6000., 7000.])
        with tempfile.TemporaryDirectory() as tmp:
            two = os.path.join(tmp, "r.txt")
            np.savetxt(two, np.column_stack([[4000., 8000.], [1000., 3000.]]))
            sigma = module._resolution_to_sigma(wave, two, "R")
            np.testing.assert_allclose(sigma * module.FWHM_CONST, wave / [1500., 2000., 2500.])

    def test_output_value_from_file(self):
        from urutau.modules import DegradeDataFlex
        module = DegradeDataFlex()
        wave = np.array([5000., 6000., 7000.])
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "fwhm_out.txt")
            np.savetxt(out, np.column_stack([[4000., 8000.], [3.0, 5.0]]))
            module.setup(**{"input type": "FWHM", "input value": 2.0,
                            "output type": "FWHM", "output value": out})
            conv = module._compute_conv_sigma(wave)
            fwhm_out = np.array([3.5, 4.0, 4.5])
            np.testing.assert_allclose(conv * module.FWHM_CONST, np.sqrt(fwhm_out ** 2 - 4.))


class TestDegradeDataFlexRefWaveRemoved(unittest.TestCase):

    def test_old_parameters_raise(self):
        from urutau.modules import DegradeDataFlex
        with self.assertRaises(ValueError):
            DegradeDataFlex(**{"input type": "R", "input value": 2260, "input ref wave": 5620})
        module = DegradeDataFlex()
        with self.assertRaises(ValueError):
            module.setup(**{"output ref wave": 5500})
        self.assertNotIn("input ref wave", module.default_parameters)


class TestModuleDefaults(unittest.TestCase):

    def test_defaults_off(self):
        from urutau.modules._starlight import StarlightOnUrutau
        module = StarlightOnUrutau()
        self.assertIs(module.default_parameters["homogenize resolution"], False)
        self.assertIsNone(module.default_parameters["data resolution"])
        self.assertIsNone(module.default_parameters["base resolution"])
        self.assertIsNone(module.default_parameters["target resolution"])


if __name__ == "__main__":
    unittest.main()
