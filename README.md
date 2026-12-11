# Sloan r-band galaxy number counts in Lockman Hole North

Analysis code and inputs for the lab report. Run the commands below from this directory using Python 3 with NumPy, SciPy, Matplotlib, Astropy, Photutils and scikit-image.

| Directory | Purpose |
| --- | --- |
| `detection/` | Source detection, deblending, artefact masks and catalogue refinement |
| `psf/` | Single-star Moffat PSF fit used for the injections |
| `calibration/` | Pan-STARRS1 stellar cross-check and the adopted count-rate calibration |
| `photometry/` | Final photometry, star rejection and observed counts |
| `injection_recovery/` | Full-field injections, saved trials and recalibrated recovery fractions |
| `number_counts/` | Completeness correction, count uncertainties and fit statistics |
| `validation/` | Euclidean-weighted injection–recovery test |
| `literature/` | Existing survey comparison script and published count tables |
| `data/` | Input Sloan r-band mosaic |

## Reproduce the reported slopes from the saved catalogues

```sh
python injection_recovery/rebin.py
python number_counts/correct_counts.py
python number_counts/fit_chi2.py
python validation/euclidean_slope_recovery.py
```

The correction uses the 5,100 saved full-field injection trials. The original photometry version used to collect those trials is kept under `injection_recovery/original_photometry/`. The reported observed counts use `photometry/`.

## Rebuild the detection and photometry catalogues

```sh
python detection/source_detection_improved.py
python detection/source_detection_neighbour_refined.py
python photometry/photometry_analysis_simple.py
```

The detector writes its large intermediate FITS files locally. To fit the injection PSF from the mosaic, run `MPLBACKEND=Agg python psf/fit_star_psf.py`. To repeat the PS1 stellar measurements after generating the refined detections, run `python -c "from calibration.check import measure; measure()"`. The original `check.py` entry point also expects two archived Yasuda comparison tables for an ancillary check. The catalogue for the stellar cross-check is included under `calibration/`.

Most analysis scripts come from the [report-era GitHub snapshot](https://github.com/Huiyun-Zheng/Y3-lab-Cycle2-Astrophysical-imaging-processing/tree/4cef2d38e3cd69f511abee85dd77a819d642bd6b). The single-star PSF fit and the standalone observed-count plot come from the local lab checkout. The archived literature script produces its original comparison plot. The published tables used for the report comparison are provided alongside it.
