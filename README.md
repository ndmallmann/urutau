# Urutau
Urutau is a modular pipeline tool developed to work with fits files and multithreading.

<img src="./logo.png" height="400"/>

[![DOI](https://zenodo.org/badge/633615260.svg)](https://zenodo.org/badge/latestdoi/633615260)


## Requirements

Urutau requires Python 3.10 and the following python libraries:

- astropy
- pandas
- scipy

They are very popular libraries used in astronomy, but, in case they are not installed in your machine, urutau's installation should include them automatically.

## Installation

### Native installation

In order to install the package, just run the following command on your terminal:

```
pip install urutau@git+https://github.com/ndmallmann/urutau.git
```

Alternatively, you could clone the repository and install it using the following commands:

```
git clone https://github.com/ndmallmann/urutau.git
pip install urutau/
```

### Using CONDA enviroments

```
conda create -n urutau python=3.10 
source activate urutau
pip install urutau@git+https://github.com/ndmallmann/urutau.git
```

### Installing the graphical interface (optional)

Urutau also ships with an optional desktop GUI (see [Graphical Interface](#graphical-interface) below) so you can configure and run a pipeline without writing a script. It depends on PyQt5, which is kept as an optional extra so people who only need the library aren't forced to install a desktop toolkit:

```
pip install "urutau[gui]@git+https://github.com/ndmallmann/urutau.git"
```

or, from a local clone:

```
pip install ".[gui]"
```

This adds a `urutau-gui` command to your terminal.



## How does it Work?

Urutau was developed for users to quickly assemble a pipeline for astronomy FITS files as well as process multiple datacubes in parallel.

The user feeds the software a series of modules to be executed in sequence (pipeline) as well as a list of target datacubes as input.

Each module can be configured based on default/general parameters (such as the name of the HDU extension to be used during the computations).

Each target can be loaded with specific parameters that will be automatically fed to each module in the pipeline (such as the redshift).

### 1. Example code

As an example, here's a bit of code that generates data based on a FLUX HDU with resampled X and Y dimension:

```
from urutau import Urutau

from urutau.modules import SpatialResampler

ur = Urutau(num_threads = 1)

resampler_config = {
    "hdu target": "DATA",
    "data type": "flux",
    "resampler size": 4
}
ur.add_module(SpatialResampler, resampler_config)

ur.read_csv(targets_dir="./cubes/",
            csv_file="./target_parameters.csv")

ur.execute("./save_folder/")
```

This snippet of code uses one single module (SpatialResampler) to resize the spatial dimensions of the "DATA" HDU from all the cubes inside the directory "./cubes/" and listed in "./target_parameters.csv".

See another example code [here](/examples/using_urutau/using_urutau.py).


### 2. Simple example to run URUTAU with Starlight (http://www.starlight.ufsc.br/) on NIRSPEC/JWST cubes

You can see the script [here](/examples/run_starlight/run_urutau_starlight_nirspec_jwst.py)

```
    """
        Urutau to run starlight on JWST NIRSPEC datacubes
    """

    from urutau import Urutau

    from urutau.modules import (
        SpatialResampler,
        SpectralResampler,
        DegradeData,
        SNMaskWithVar,
        StarlightOnUrutau,
        SNMaskWithError,
    )



    def nirspec_JWST():
        
        # Start urutau with 3 threads
        urutau = Urutau(num_threads = 1)

        # First spectral resampler for the data hdu
        data_spec_resample_cfg = {
            "hdu target": "SCI",
            "data type": "flux",
            "resample size": 1.
        }
        urutau.add_module(SpectralResampler, data_spec_resample_cfg)

        # Second spectral resampler for the stat hdu
        stat_spec_resample_cfg = {
            "hdu target": "ERR",
            "data type": "error",
            "resample size": 1.
        }
        urutau.add_module(SpectralResampler, stat_spec_resample_cfg)

        # Signal To Noise Mask With Error
        sn_mask_cfg = {
            "hdu flux": "SCI_BIN",
            "hdu error": "ERR_BIN",
            "sn window": [21910.00, 21966.00],
            "thresholds": [5, 10]
        }
        urutau.add_module(SNMaskWithError, sn_mask_cfg)

        # Run Starlight
        population_ages = {
            "xyy": (2., 1E7),
            "xyo": (1E7, 5.6E7),
            "xiy": (5.6E7, 5E8),
            "xii": (5E8, 8E8),
            "xio": (8E8, 2E9),
            "xo": (2E9, 13E9)
        }
        # SFR from stellar populations (see Riffel+2021 for details) this is just an example
        sfr_age_par = {
        "SFR_100": (2.,1.E8),
        "SFR_200": (2.,2.E8)
        }

        # AGN featureless  and hot dust components (see Riffel+2009 for details)
        fc_par = {
        "FC_25":  (0.25,0.25),
        "FC_50":  (0.5,0.5),
        "FC_75":  (0.75,0.75),
        "FC_tot": (0.245,0.75)
        }
        
        bb_par = {
        "BB_Cool": (699,1000),
        "BB_hot": (1000,1400),
        "BB_Tot": (699,1400)
        }
        
        # Setting up all the configurations 
        starlight_cfg = {
            "starlight path": "/home/riffel/WorkOn/nirspec_JWST/starlight/StarlightChains.exe",
            "default grid file": "/home/riffel/WorkOn/nirspec_JWST/starlight/grid_example.inp",
            "hdu flux": "SCI_BIN",
            "hdu error": "ERR_BIN",
            "hdu flag": "SN_MASKS_5",
            "number of threads": 48 ,
            "population ages": population_ages,
            "sfr ages" : sfr_age_par,
            "fc exps": fc_par,
            "bb temps": bb_par,
            "keep tmp": True,

        }
        urutau.add_module(StarlightOnUrutau, starlight_cfg)

        # Load targets
        urutau.read_csv(targets_dir="./cubes/",
                        csv_file="./cubes/cubes.csv")

        # Execute urutau
        urutau.execute("./runs/", save_config=True, debug=True)
    if __name__=="__main__":
        nirspec_JWST()

```

just save this in a script to run it or download it [here](/examples/run_starlight/run_urutau_starlight_nirspec_jwst.py)


### 3. Simple example to run URUTAU with Starlight (http://www.starlight.ufsc.br/) on MaNGA cubes

You can see the script [here](/examples/run_starlight/run_urutau_manga.py)

```
    """
        Urutau for MANGA
    """

    from urutau import Urutau

    from urutau.modules import (
        SpatialResampler,
        SpectralResampler,
        ButterworthFilter,
        DegradeData,
        SNMaskWithVar,
        SNMaskWithIVar,
        StarlightOnUrutau,
    )



    def quick_manga():
        
        # Start urutau with 3 threads
        urutau = Urutau(num_threads = 1)

        # First BW filter for the data hdu
        data_BW_cfg = {
            "hdu flux": "FLUX",
            "order": 3,
            "range": 0.3
        }
        urutau.add_module(ButterworthFilter, data_BW_cfg)


        # Run Starlight
        population_ages = {
            "xyy": (0., 1E7),
            "xyo": (1E7, 5.6E7),
            "xiy": (5.6E7, 5E8),
            "xii": (5E8, 8E8),
            "xio": (8E8, 2E9),
            "xo": (2E9, 13E9)
        }
        
        # Just an example
        sfr_age_par = {

        "SFR_1E6": (2,1.001E6), 
        "SFR_5E6": (2,5.621E6), 
        "SFR_10E6": (2,10.001E6),
        "SFR_14E6":(2,14.1001E6),
        "SFR_20E6": (2,20.001E6),
        "SFR_30E6": (2,31.6001E6),
        "SFR_56E6": (2,56.201E6),
        "SFR_100E6":(2,100.001E6),
        "SFR_200E6": (2,200.001E6)
        }



        # AGN featureless just an example
        fc_par = {
        "FC_150": (1.49,1.51)
        }
        
        
        # Note that you can use the MaNGA spectral Mask in the hdu flag
        starlight_cfg = {
            "starlight path": "./starlight/StarlightChains_v04.amd64_g77-3.4.6-r1_static.exe",
            "default grid file": "./starlight/reference_grid_manga.in",
            "hdu flux": "FLUX_BW",
            "hdu ivar": "IVAR",
            "hdu flag": "SN_MASKS_1",
            "number of threads": 16 ,
            "population ages": population_ages,
            "sfr ages" : sfr_age_par,
            "fc exps": fc_par,
            "keep tmp": True

        }
        urutau.add_module(StarlightOnUrutau, starlight_cfg)

        # Load targets
        urutau.read_csv(targets_dir="./mangaTest/",
                        csv_file="./mangaTest/targets.csv")

        # Execute urutau
        urutau.execute("./mangaTest/out/", save_config=True, debug=True)

    if __name__=="__main__":
        quick_manga()
```

just save this in a script to run it or download it [here](/examples/run_starlight/run_urutau_manga.py)


#### 4. Example of the CSV file

```
    target,redshift,galaxy distance,ebv
    manga-CUBE-LINCUBE.fits,0.00145,4.21,1.288
```

#### 5. Example of the starlight reference grid file

```
    1                                                     [Number of fits to run]
    /basesdir/                                            [base_dir]
    /obsdir/                                              [obs_dir]
    /mask_dir/                                            [mask_dir]
    /Output/                                              [out_dir]
    123456                                                [your phone number]
    5650.0                                                [llow_SN]   lower-lambda of S/N window
    5750.0                                                [lupp_SN]   upper-lambda of S/N window
    4800.0                                                [Olsyn_ini] lower-lambda for fit
    6850.0                                                [Olsyn_fin] upper-lambda for fit
    1.0                                                   [Odlsyn]    delta-lambda for fit
    1.0                                                   [fscale_chi2] fudge-factor for chi2
    FIT                                                   [FIT/FXK] Fit or Fix kinematics
    1                                                     [IsErrSpecAvailable]  1/0 = Yes/No
    1                                                     [IsFlagSpecAvailable] 1/0 = Yes/No
    mock.spec   StCv04.C11.config   BaseM23UN130SY   Masks.EmLines.SDSS.gm   CCM   0.0   150.0   mock_out.spec

```

### A few newer additions to StarlightOnUrutau and execute()

A couple of small but handy parameters were added since the examples above were written:

- `StarlightOnUrutau` accepts an optional `"mask file"` parameter that overrides the mask taken from the reference grid file. Like any other parameter, it can be set per-target through the targets CSV (e.g. a `mask file` column), so different galaxies can use different emission-line masks without needing separate grid files for each of them.
- `StarlightOnUrutau` also accepts `"timeout mode"` ("none", "fixed" or "adaptive"), `"timeout minutes"`, `"timeout window"` and `"timeout multiplier"`, which let you automatically kill a spaxel's STARLIGHT process if it takes too long to converge — either after a fixed number of minutes, or after a multiple of the average time taken by the last few spaxels that finished normally. A killed spaxel is simply recorded as a failed spaxel, same as any other STARLIGHT failure.
- `StarlightOnUrutau` accepts `"stellar norm light"` (default `False`), which sets how the light-weighted mean age and metallicity (`Mage_L`, `MZ_L`) are normalized:
  - `False` (default, previous behavior): the light fractions are taken relative to the **total** light (SSPs + featureless continuum/black bodies), so all components add up to 100% and the AGN components effectively enter with log t = 0 and Z = 0.
  - `True`: the fractions are renormalized to the **stellar** light only, which gives the mean age and metallicity of the stellar population alone.

  The two are related by `value_stellar = value_total / (1 - FC/100)`, where FC is the total percentage of light in the AGN components (FC + BB). Only `Mage_L` and `MZ_L` change; the population vectors, the FC/BB fractions and the mass-weighted quantities are the same in both cases. The convention used is recorded in the `PopBins` header (`LNORM = TOTAL` or `STELLAR`) and in the comments of the `Mage_L`/`MZ_L` cards.
- `StarlightOnUrutau` can bring the data and the base to a **common spectral resolution** before fitting (`"homogenize resolution": True`, default `False`). This matters whenever the instrument line-spread function (LSF) is broader than the base in part of the fit window (e.g. MUSE vs. MILES in the blue): otherwise STARLIGHT absorbs the difference into the stellar velocity dispersion. Before STARLIGHT runs, urutau:
  1. compares the data resolution with the base resolution. Everything is taken as rest frame: the data resolution is used as given, with no 1+z correction (only a few per cent at low z, i.e. ~1 km/s in σ\*), so the common resolution depends only on the settings and **one copy of the base serves the whole sample**;
  2. chooses the common resolution (`"target resolution"`):
     - `None` / `"max"` (default): **wavelength dependent**, FWHM(λ) = max(data(λ), base(λ)) — where the data are broader the base is degraded to follow them, where the data are sharper they are degraded to the base, so neither side loses more resolution than needed;
     - `"auto"`: a constant FWHM, the broadest of data and base inside the fit window of the grid file (`Olsyn_ini`–`Olsyn_fin`);
     - a number: a constant FWHM in Å;
  3. convolves the base spectra to it — a copy is written once next to the bases directory, as `<bases dir>_urutau_<base list>_FWHM<base>to<target>/` (constant base and target) or `..._LSF<hash>/` (wavelength-dependent target or base; the target curve is saved in `URUTAU_TARGET_FWHM.txt`), and reused by later targets and runs with the same base resolution and target; AGN components are copied unchanged;
  4. convolves the data of each cube where they are sharper than the common resolution (the error is convolved like the flux, as in `DegradeData`), and saves the convolved cube as `FLXHOMOG` (and `ERRHOMOG` when there is an error HDU), with the WCS of the input. Kernels narrower than a pixel use 3 points with the exact variance.

  A summary is printed before the fits (`[RESOLUTION] ...`) and stored in the `PopBins` header (`RESHOMOG`, `RES_MODE`, `RES_FWHM`, `RES_FMIN`, `RES_BASE`, `RES_BMIN`, `RES_DMIN`, `RES_DMAX`, `RES_DBAS`, `RES_DDAT`). The STARLIGHT velocity dispersion is then the intrinsic one, with no further instrumental correction. Parameters:
  - `"data resolution"`: resolution of the data as they reach the module (after any `DegradeData` step), with its wavelengths taken as rest frame, with the same units as `DegradeDataFlex`: `{"R": value}`, `{"FWHM": value}` or `{"sigma": value}` (Å), or a plain number (FWHM in Å). `value` is a number, or two columns (wavelength, value) — the path of a text file or an `(N, 2)` array — interpolated onto whatever grid is used (data, base or `DegradeDataFlex`; edge values outside the table), whatever the sampling of either. `R` always means FWHM = λ/R; for R quoted at a reference wavelength, use `{"FWHM": λ_ref/R}`. A polynomial FWHM(λ) in Å is also accepted, `{"poly": [c_n, ..., c_0]}` (numpy `polyval` order).
  - `"base resolution"`: resolution of the base (rest frame): a plain number is a constant FWHM in Å (e.g. `2.51` for MILES); for bases whose resolution varies with wavelength use `{"R": value}`, `{"FWHM": value}` or `{"sigma": value}`, where `value` is a number or two columns (wavelength, value) as above, e.g. `{"R": 10000}` for a base at constant R, or `{"FWHM": "base_fwhm.txt"}`.
  - `"target resolution"`: `None`/`"max"` (default), `"auto"` or a number, see above.

  Examples, for MUSE data and a MILES base:

  ```python
  # data at their original resolution (no DegradeData step)
  "homogenize resolution": True,
  "data resolution": {"FWHM": "muse_lsf.txt"},   # two columns: lambda, FWHM (A); or {"R": 3027}
  "base resolution": 2.51,
  # "target resolution": None                    # default: FWHM(lambda) = max(data, base)

  # after DegradeDataFlex (R 3027 -> FWHM 3.0 A): what leaves it is the broadest of both
  "data resolution": {"max": [{"R": 3027}, {"FWHM": 3.0}]},
  ```

  The copy of the base depends only on the data resolution, the base resolution and the target mode, so a sample observed with the same settings uses a single copy.

  In the GUI this is part of panel 4 ("Spectral Resolution"). The data (input) resolution is given once and feeds two options, which can be used alone or together: *Degrade the data* (observed frame, `DegradeDataFlex`) and *Homogenize with the STARLIGHT base* (rest frame, with the choice of common resolution: λ-dependent, constant automatic or fixed). The input, the degradation output and the base resolution are each given as R, FWHM or sigma, with a number or a file with two columns (λ, value). When both options are on, the homogenization uses what leaves the degradation (at each λ, the broadest of its input and output).
- `DegradeDataFlex` "input value" / "output value" also accept two columns (wavelength, value), as a text file or an `(N, 2)` array, interpolated onto the cube wavelengths. The former `"input ref wave"` / `"output ref wave"` parameters were removed (scripts using them now stop with an error explaining the change): `"R"` always means a constant resolving power, FWHM = λ/R; for R quoted at a reference wavelength, use `"FWHM"` with value λ_ref/R.
- `Urutau.execute()` accepts `overwrite` (default `True`, matching the previous behavior). Setting it to `False` makes Urutau skip a target entirely — none of its modules are run — if its output file already exists in the save path, which is convenient when resuming a large batch that was interrupted partway through.

## Graphical Interface

If you'd rather not write a script by hand, Urutau also ships with a graphical interface (a PyQt5 desktop app) that lets you configure and run a full pipeline — resolution degradation, spatial/spectral resampling, dereddening, signal-to-noise masking and STARLIGHT fitting — just by filling in forms, then hit "Run Urutau".

See [Installing the graphical interface](#installing-the-graphical-interface-optional) above for how to get it; once installed, just run `urutau-gui` from your terminal.

Everything you can do in the GUI maps directly onto the script API described above — it's the same `Urutau` object, the same modules, and the same parameters, just filled in through forms instead of Python code. On top of that, it also gives you:

- **An editable targets table** instead of hand-writing the CSV: add or remove galaxies and columns directly in the app, or load/save an existing CSV file. Any extra column (redshift, E(B-V), galaxy distance, a custom STARLIGHT mask file, ...) becomes a per-target override, exactly like `Urutau.read_csv()` already supports.
- **Per-target custom masks**, using the `"mask file"` addition described above: add a `mask file` column to the targets table (or set a single override for every target) to give individual galaxies their own emission-line mask.
- **A base/population sanity check**: a button cross-checks your STARLIGHT population-age bins against the actual stellar base file referenced by the grid, and warns you if an AGN component (featureless continuum, hot dust, ...) ended up inside a stellar age bin by mistake — those belong in their own dedicated fields instead.
- **A per-spaxel process timeout** (fixed or adaptive, see above), configurable right from the Starlight panel.
- **Skip vs. overwrite**, so you can safely resume an interrupted batch without recomputing galaxies you already have.
- **Save and load a full configuration** as a JSON file, so a pipeline you set up once can be reopened, tweaked and rerun later.
- **Export a standalone script**: turn your current configuration into a plain `.py` file that reproduces the exact same pipeline without needing the GUI at all — handy for running it on a cluster or any headless machine.

## Creating Modules

Urutau wouldn't be very useful without the possibility of creating modules for the pipeline.

In order to create a module, the user needs to import the base module (an abstract class) created for this software as exemplified here:

```
from astropy.io import fits
from urutau.modules import AbstractModule

class MyModule(AbstractModule):
    """
        My module doc
    """

    def _set_init_default_parameters(self) -> None:
        ...

    def execute(self, input_hdu: fits.HDUList) -> fits.HDUList:
        ...
```

as a requirement, the module must define the methods "_set_init_default_parameters" and "execute".

Here is an [example](/examples/creating_modules/creating_simple.py) of how to create a very simple module.
## Citation

If you use urutau, please cite it using the Zenodo DOI [10.5281/zenodo.8263935](https://doi.org/10.5281/zenodo.8263935) (always resolves to the latest version) or the metadata in [CITATION.cff](CITATION.cff).

## License

Urutau is distributed under the [MIT License](LICENSE).
