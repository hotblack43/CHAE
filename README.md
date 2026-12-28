# Chae flat-field calibration for the Canon EOS 450D

This experiment estimates the large-scale response of the camera and lens
from 30 overlapping, rotated exposures of a structured indoor scene.
The four Bayer phases are fitted separately after subtracting a master
dark made from 16 capped frames. The output grid measures 357 × 238 cells.

[Reduction and tests](results/20261228/README.md) ·
[Relative gains, counts and weights (FITS)](results/20261228/chae_flat.fits) ·
[Comparative literature review](Chae_review.pdf)

![Four response maps and held-out predictions](results/20261228/chae_diagnostics.png)

![Central response, data weights and repeatability](results/20261228/centre_diagnostics.png)

## Reproduction

The scripts expect the local observation directory
`../IMAGES_CANON/captures/selfcal-20261228/` with the original CR2 files,
`frames.csv` and the `darks/` subdirectory including its transfer log.
Install dcraw and ExifTool and use Python with NumPy, SciPy, Astropy, OpenCV
and Matplotlib. The reduction notes give the commands used on pth-13.
Run `make_master_dark.py` first to rebuild the local master if necessary.

This repository contains the reduction, tests, review, calibration flat,
diagnostics and validation tables. The exposures, master dark, corrected
image cube, downloaded papers and intermediate arrays remain local.
The first commit preserves the original smooth-wall reduction.
