# Canon EOS 450D self-calibration, 28 December 2026

The 30-frame Chae fit recovers a broad, nearly radial response in all four
Bayer planes. The median response beyond a radius of 0.55 frame widths is
68–69% of the median inside 0.10 widths, using supported cells only and
measuring from the grid centre. The very centre and part of the upper left
have insufficient coverage. There is no independent uniform-source flat for
absolute validation. Treat this as a provisional correction for vignetting
at 55 mm and f/5.6. Individual photosite gains remain unresolved.

## Independent frame test

A separate fit used 24 exposures. The six test frames were IMG_8099, 8100,
8106, 8107, 8119 and 8120. Each plane improved on five of six against a
unity flat. IMG_8120 worsened in all four planes (G1 from 2.52% to 2.75%).
Fitting frame brightness gave only a small additional improvement in the
median over holding it constant during training.

| Plane | Unity RMS % | Fixed brightness RMS % | Chae RMS % | Odd/even log difference RMS % |
|---|---:|---:|---:|---:|
| R | 3.212 | 2.833 | 2.823 | 1.57 |
| G1 | 3.013 | 2.572 | 2.558 | 1.60 |
| G2 | 2.966 | 2.528 | 2.511 | 1.58 |
| B | 5.119 | 4.886 | 4.840 | 2.76 |

The first three columns are medians of frame-wise fractional prediction RMS,
100 times the RMS of observed / predicted signal minus one. The unity model
fits scene and frame levels. The fixed model fits scene and detector gains.
Chae fits all three. Each model uses the same accepted cells within a plane.
Registration and the wall mask use each test image. A separate brightness
factor per plane and test image comes from the mean log residual on roughly
one fifth of eligible cells in disjoint 8 × 8 patches. The remaining cells
give the test scores. Predictions require at least four training observations
at a detector cell and over 99% of interpolation weight on scene cells with
training weight at least two. See validation.csv for scores with and without
brightness adjustment and for radii below 0.25 and at least 0.40 frame widths.

The last column compares separate fits of the 15 odd and 15 even frame IDs
on common support after removing a constant log offset. It measures
repeatability. The test residuals also include photon noise, registration
error and scene changes. The G1 noiseless injection using the actual
geometry and masks recovered the simulated log gain to 0.0665% RMS after
removing a constant. This checks the solver under its own forward model.

## Reduction

Inputs are IMG_8097.CR2 through IMG_8126.CR2 in
/home/pth/WORKSHOP/IMAGES_CANON/captures/selfcal-20261228 and the 16-frame
master dark in /home/pth/WORKSHOP/CHAE/calibration/20261228/master_dark_iso1600_1-125s.fits.
All exposures were at ISO 1600 and 1/125 s. The decoder preserves native
sensor orientation. Subtract the master including its pedestal once.
Exclude flagged photosites and raw values at or above 15500 ADU.
Crop two columns at left and four at right. Form separate means for R, G1,
G2 and B within each 12 × 12 sensor block, requiring at least 28 of 36
samples per phase. Select smooth, bright wall patches using bin_chae.py.
This accepts 54–67% of the field per exposure.

The solver adapts [Chae (2004a)](https://doi.org/10.1023/B:SOLA.0000033357.72303.89)
to camera roll. SIFT matches and RANSAC determine translations, rotations
(−89.28° to +70.90°) and isotropic scales relative to IMG_8111.
The median of the 29 inlier median distances is 1.36 Bayer units (2.72 raw
pixels). Geometry stays fixed. The model adds the log scene sampled at the
transformed coordinate, log detector gain and log frame brightness.
Normalised bilinear backprojection estimates the scene. Mean residuals per
detector cell and per frame update the two other terms with zero-mean log
constraints. The last gain update after 320 iterations was below 3.2e-7
RMS in natural logs for all four full-data fits.

## Products

- chae_diagnostics.png shows the maps, radial profiles and G1 test errors.
- chae_flat.fits contains the 30-frame relative gains with geometric mean
  one per plane, in NumPy order (4, 238, 357). NFRAMES gives accepted counts.
  Cells with fewer than four observations have NaN gain. About 98.1% of the
  grid has support. TRAIN24 and FIXED24 contain the two validation flats.
  SPLITLOG contains the centred odd/even log ratio times 100.
- wall_corrected.fits contains dark-subtracted, gain-divided block means in
  ADU, in NumPy order (30, 4, 238, 357). NaN marks excluded wall cells or
  unavailable gain. The frame brightness factors remain in the data.
- illumination.csv lists the full-data frame factors. registration.csv and
  transforms.npy give the geometry in half-resolution Bayer coordinates.
  summary.csv, validation.csv and convergence.csv record the numerical checks.

## Reproduce on pth-13 with the existing master dark

```bash
cd /home/pth/WORKSHOP/CHAE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for script in prepare_chae.py register_chae.py bin_chae.py solve_chae.py report_chae.py
do
    uv run --offline --no-project --python /usr/bin/python3 python -B "$script" || break
done
uv run --offline --no-project --python /usr/bin/python3 python -B -m unittest -v test_chae test_master_dark
```
