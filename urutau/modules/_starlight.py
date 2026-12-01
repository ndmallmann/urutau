"""
    Starlight Urutau Module
"""

from astropy.io import fits

from ..starlight_utils import GridReader, StarlightGeneric

from ._module_base import AbstractModule


class StarlightOnUrutau(AbstractModule):
    """
        This module requires the stellar population fitting code
        STARLIGHT. For more details on STARLIGHT and installation instructions visit:
        http://www.starlight.ufsc.br/ 
        
        Starlight module for urutau.

        Default Urutau Parameters:
            - "number of threads" = number of starlight executables to run in parallel (default = 1)
            - "starlight path" = path for starlight's executable (default = "")
            - "default grid file" = reference grid file (default = "")
            - "hdu flux" = hdu name with flux data (default = "FLUX")
            - "galaxy distance" = galaxy distance in Mpc (default = 0.)
            - "population ages" = population age limits (default = {"x": [0, 13E9]})
            - "hdu ivar" = [Optional] hdu name with inverse variance data (default = None)
            - "hdu error" = [Optional] hdu name with error data (default = None)
            - "hdu flag" = [Optional] hdu name with mask data (default = None)
            - "sfr ages" = [Optional] star formation rate age limits (default = {})
            - "ret mass ages" = [Optional] returned mass age limits (default = {})
            - "fc exps" = [Optional] featureless continuum exponent limits (default = {})
            - "bb temps" = [Optional] black body temperature limits (default = {})
            - "redshift" = [Optional] redshift (for correction) (default = 0.)
            - "normalization factor" = [Optional] flux's normalization value (default = 1.).
              Multiplied into the spectrum (flux and error) before the STARLIGHT synthesis,
              so the derived masses, SFRs and returned masses already include it.
            - "flux unit" = [Optional] flux unit's unit (default = "")
            - "keep tmp" = [Optional] keep temp files (True) or not (False) (default = False)
            - "mask file" = [Optional] overrides the mask file name taken from
              "default grid file" (default = None, i.e. use the grid file's own
              mask). The file must still live in the grid's [mask_dir]. Since
              this is a regular config key, it can be set per-target through
              Urutau.read_csv()'s per-target overrides (e.g. a "mask file"
              column in the targets CSV), allowing a different emission-line
              mask per galaxy.
            - "timeout mode" = [Optional] "none" (default, never kills a
              spaxel's STARLIGHT process), "fixed" (kills a process running
              longer than "timeout minutes") or "adaptive" (kills a process
              running longer than "timeout multiplier" times the rolling
              average duration of the last "timeout window" spaxels that
              finished normally in this same target — capped at "timeout
              minutes", so a high rolling average can never push the
              effective timeout past it; "timeout minutes" is also used as
              the fallback limit while fewer samples than that exist yet)
            - "timeout minutes" = [Optional] fixed timeout in minutes; in
              "adaptive" mode it is both the warm-up fallback and the hard
              ceiling on the computed timeout (default = None, i.e. no limit
              in "fixed"/warm-up, and no ceiling in "adaptive")
            - "timeout minimum minutes" = [Optional] floor (minutes) under
              the computed "adaptive" timeout: if the rolling average is
              low, the effective timeout is still never allowed to drop
              below this, so ordinary spaxels that are only a bit slower
              than usual aren't killed just because the recent average
              happened to dip. Ignored in "none"/"fixed" modes and during
              the adaptive warm-up (default = None, i.e. no floor)
            - "timeout window" = [Optional] number of recent per-spaxel
              durations averaged in "adaptive" mode (default = 15)
            - "timeout multiplier" = [Optional] multiplier applied to that
              rolling average in "adaptive" mode (default = 2.0)
            - "stellar norm light" = [Optional] light normalization of the
              light-weighted mean age and metallicity (Mage_L, MZ_L).
              False (default): fractions of the total light (SSPs + FC/BB),
              i.e. the AGN components count as log t = 0 and Z = 0. True:
              renormalized to the stellar light only, so that
              value_stellar = value_total / (1 - FC/100). The convention used
              is recorded in the PopBins header (LNORM = TOTAL or STELLAR).
            - "homogenize resolution" = [Optional] True to bring the data and
              the base to a common spectral resolution before STARLIGHT runs
              (default = False). The data resolution and the base resolution
              are compared and the common resolution is chosen as set by
              "target resolution" (by default, the broadest of the two at each
              wavelength). Everything is taken as rest frame: the data
              resolution is used as given, with no 1+z correction (a few per
              cent at low z), so the common resolution depends only on these
              settings and one copy of the base serves the whole sample. The
              base spectra are convolved to it (a cached copy is written next
              to the bases dir, named
              <bases dir>_urutau_<base list>_FWHM<base>to<target> or
              _LSF<hash>, and reused by every target and run with the same
              settings; AGN components are copied unchanged) and the data of
              each cube are convolved where they are sharper; the convolved
              cube is saved as FLXHOMOG (and ERRHOMOG with an error HDU). A
              summary is printed before the fits and stored in the PopBins
              header (RESHOMOG, RES_MODE, RES_FWHM, ...).
            - "data resolution" = [Optional] LSF of the data as they reach
              this module (after any DegradeData step), with its wavelengths
              taken as rest frame (see above):
              a number (constant FWHM in A), {"R": value}, {"FWHM": value}
              or {"sigma": value} (A), as in DegradeDataFlex, where value is
              a number or two columns (wavelength, value) given as the path
              of a text file or as an (N, 2) array, interpolated onto
              whatever grid is used (data or base). R means FWHM = lambda / R.
              {"poly": [c_n, ..., c_0]} gives
              FWHM(lambda) in A (numpy.polyval order)
              (default = None; required with "homogenize resolution")
            - "base resolution" = [Optional] resolution of the base spectra
              (rest frame): a number (constant FWHM in A, e.g. 2.51 for MILES),
              or {"FWHM": value}, {"sigma": value} or {"R": value} (A), where
              value is a number or two columns (wavelength, value), as in
              "data resolution", for bases whose resolution varies with
              wavelength (e.g. constant R). {"poly": [...]} works as in
              "data resolution" (default = None; required with
              "homogenize resolution")
            - "target resolution" = [Optional] common resolution (rest frame):
              None or "max" = wavelength dependent, max(data(lambda), base):
              the base follows the data where they are broader and the data
              are degraded to the base where they are sharper; "auto" =
              constant, the broadest data or base FWHM in the fit window;
              a number = constant FWHM in A (default = None, i.e. "max")

        Obs: a killed spaxel is simply left without a STARLIGHT output file,
            so it is picked up by the existing failed-spaxel handling exactly
            like any other STARLIGHT failure (e.g. non-convergence) — no
            special-casing needed downstream. All four timeout parameters are
            regular config keys, so — like any other parameter — they can be
            set per-target via Urutau.read_csv()'s per-target overrides.

        Resulting Extension Names = "BaseAgeMetal", "POPBINS", "PopVecsL",
            "PopVecsM", "PopVecsMini", "FLXOBS", "FLXSYN", "WEIGHT"
            (+ "FLXHOMOG", "ERRHOMOG" with "homogenize resolution")

        Obs:
            population ages is a dictionary containing tuples with min and max
            age limits, the keys are the population names. Ex:

            {
                "xy": [0, 1E3],
                "xi": [1E3, 10E6]
            }

            flag_hdu can be a 2D matrix (per spaxel mask) or 3D matrix (per 
            wavelength mask)

            starlight ignores flag if error is not available

        Datacubes must contain HDU with EXTNAME = flux_hdu (str or int) and the
        following header parameters:
            - "CD3_3" or "CDELT3"  =  DELTA LAMBDA
            - "CRPIX3" =  ARRAY POSITION OF CENTRAL WAVELENGTH
            - "CRVAL3" =  CENTRAL WAVELENGTH VALUE
    """

    name = "Starlight Wrapper"

    def _set_init_default_parameters(self) -> None:

        self.default_parameters["number of threads"] = 1
        self.default_parameters["starlight path"] = ""
        self.default_parameters["hdu flux"] = "FLUX"
        self.default_parameters["hdu ivar"] = None
        self.default_parameters["hdu var"] = None
        self.default_parameters["hdu error"] = None
        self.default_parameters["hdu flag"] = None

        self.default_parameters["population ages"] = {"x": [0, 13E9]}
        self.default_parameters["sfr ages"] = {}
        self.default_parameters["ret mass ages"] = {}
        self.default_parameters["fc exps"] = {}
        self.default_parameters["bb temps"] = {}
        self.default_parameters["galaxy distance"] = 0.
        self.default_parameters["redshift"] = 0.
        self.default_parameters["normalization factor"] = 1.
        self.default_parameters["flux unit"] = ""

        self.default_parameters["default grid file"] = ""
        self.default_parameters["mask file"] = None

        self.default_parameters["keep tmp"] = False

        self.default_parameters["timeout mode"] = "none"
        self.default_parameters["timeout minutes"] = None
        self.default_parameters["timeout minimum minutes"] = None
        self.default_parameters["timeout window"] = 15
        self.default_parameters["timeout multiplier"] = 2.0
        self.default_parameters["stellar norm light"] = False

        self.default_parameters["homogenize resolution"] = False
        self.default_parameters["data resolution"] = None
        self.default_parameters["base resolution"] = None
        self.default_parameters["target resolution"] = None

    def execute(self, input_hdu: fits.HDUList) -> fits.HDUList:

        num_threads = self["number of threads"]
        sl_path = self["starlight path"]
        flux = self["hdu flux"]
        ivar = self["hdu ivar"]
        var = self["hdu var"]
        error = self["hdu error"]
        flag = self["hdu flag"]

        extra_par = dict()
        if ivar is not None:
            extra_par["ivar_hdu"] = ivar
        if var is not None:
            extra_par["var_hdu"] = var
        if error is not None:
            extra_par["error_hdu"] = error
        if flag is not None:
            extra_par["flag_hdu"] = flag

        wrapper = StarlightGeneric(sl_path, flux, num_threads, **extra_par)

        pop_par = self["population ages"]
        sfr_par = self["sfr ages"]
        fc_par = self["fc exps"]
        bb_par = self["bb temps"]
        ret_mass_par = self["ret mass ages"]

        gal_dist = self["galaxy distance"]
        redshift = self["redshift"]
        norm_factor = self["normalization factor"]
        flux_unit = self["flux unit"]

        grid_reader = GridReader(self["default grid file"])

        first_entry = grid_reader.input_entries[0]
        grid = grid_reader.parameters

        grid.starlight_config = first_entry["config"]
        grid.master_base_file = first_entry["base"]
        grid.mask_file = self["mask file"] if self["mask file"] else first_entry["mask"]
        grid.reddening_law = first_entry["reddening"]
        grid.vel_recession = first_entry["v0"]
        grid.vel_dispersion = first_entry["vd"]

        synt_hdus = wrapper.run_starlight(input_hdu, grid, pop_par, sfr_par, fc_par,
                                          bb_par, gal_dist, norm_factor, flux_unit,
                                          redshift, ret_mass_age_par=ret_mass_par,
                                          keep_tmp=self["keep tmp"],
                                          timeout_mode=self["timeout mode"],
                                          timeout_minutes=self["timeout minutes"],
                                          timeout_minimum_minutes=self["timeout minimum minutes"],
                                          timeout_window=self["timeout window"],
                                          timeout_multiplier=self["timeout multiplier"],
                                          stellar_norm_light=self["stellar norm light"],
                                          homogenize_resolution=self["homogenize resolution"],
                                          data_resolution=self["data resolution"],
                                          base_resolution=self["base resolution"],
                                          target_resolution=self["target resolution"])

        return synt_hdus
