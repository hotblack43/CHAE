# Canon EOS 450D self-calibration, 28 December 2026

The weighted Chae fit yields a gain estimate at every 12 × 12 sensor block
in all four Bayer phases. The median beyond a radius of 0.55 frame widths
is 68–70% of the median inside 0.10 widths, measuring from the grid centre.
The result describes broad vignetting at 55 mm and f/5.6. There is no
independent uniform-source flat or individual photosite calibration.

## Centre of the field

The old brightness and contrast cuts left a 752-cell connected gap in
green 1 (G1). The revised fit uses real observations from all 30 frames
at each of those positions in every plane. In this area the median sum of
data weights ranges from 2.82 to 3.19 out of 30. The neighbourhood penalty
therefore contributes appreciably. See [the centre maps](centre_diagnostics.png)
and [the measured footprint](centre.csv). The odd/even log-gain differences
here are 1.90%, 2.07%, 2.15% and 2.75% RMS in R, G1, G2 and B.

The six withheld images show **no demonstrated improvement on the central
target**. Within 18 cells of the detector centre, the median frame-wise
RMS rises slightly against a unity flat in all four planes. This circular
test region is defined geometrically, separately from the irregular gap.
The residuals include scene reconstruction, registration and noise. Sharp
edges are particularly sensitive to interpolation and misalignment.

| Plane | Central unity RMS % | Central weighted Chae RMS % | Whole field unity RMS % | Whole field weighted Chae RMS % |
|---|---:|---:|---:|---:|
| R | 21.41 | 21.49 | 12.11 | 11.99 |
| G1 | 19.63 | 19.72 | 9.72 | 9.51 |
| G2 | 19.39 | 19.47 | 9.73 | 9.54 |
| B | 20.48 | 20.55 | 18.33 | 18.11 |

## Comparison on the original wall regions

A separate 24-frame fit excluded IMG_8099, 8100, 8106, 8107, 8119 and 8120.
The wall test uses the same cells as the original reduction. Each plane
improves against unity for five of six frames. IMG_8120 worsens in all
four (G1 from 2.52% to 2.70%). The revised method slightly reduces median
wall errors compared with the original fit. The changes are small relative
to the differences between exposures.

| Plane | Unity RMS % | Original Chae RMS % | Revised fixed brightness RMS % | Revised Chae RMS % | Whole grid odd/even RMS % |
|---|---:|---:|---:|---:|---:|
| R | 3.207 | 2.823 | 2.808 | 2.799 | 1.42 |
| G1 | 3.009 | 2.558 | 2.548 | 2.539 | 1.48 |
| G2 | 2.960 | 2.511 | 2.514 | 2.500 | 1.48 |
| B | 5.113 | 4.840 | 4.817 | 4.801 | 2.29 |

For prediction tests, take 100 times the RMS of (observed / predicted − 1)
over eligible cells in one exposure and report the median over six
exposures. Unity fits scene and frame levels. Fixed fits scene and gain.
Chae fits all three. Unity and fixed in these tables use the revised
weighting. The original Chae column comes from original_validation.csv
in this directory, preserved from commit 815394b.

Registration and signal selection use the test image. For each model,
frame and plane, the mean log residual on disjoint 8 × 8 patches covering
about one fifth of eligible wall cells sets the brightness adjustment.
All tests exclude those patch locations. Predictions require four training
observations at the detector cell and at least 99% of interpolation weight
on scene cells with occupancy at least two. The wall test reconstructs
these criteria with the original smooth-wall cuts. The extended test uses
the broader selection and the same brightness adjustment.

The odd/even statistic is the RMS difference of log gains times 100 between
two 15-frame fits on common support after removing a global offset. It
measures repeatability. A noiseless G1 simulation with the same geometry
and starting weights recovered a known log gain to 0.062% RMS after
removing a constant. This checks behaviour under the assumed forward model.

## Reduction

Inputs are IMG_8097.CR2 through IMG_8126.CR2 in
/home/pth/WORKSHOP/IMAGES_CANON/captures/selfcal-20261228 and the 16-frame
master dark in /home/pth/WORKSHOP/CHAE/calibration/20261228/master_dark_iso1600_1-125s.fits.
All exposures were at ISO 1600 and 1/125 s. Decode in native orientation,
subtract the master including its pedestal once and exclude flagged
photosites and raw values at or above 15500 ADU. Crop two columns at left
and four at right. Form separate means for R, G1, G2 and B within each
12 × 12 sensor block, requiring at least 28 of 36 samples per phase and
positive means for all four phases. This retains 99.44% of block observations.

The solver adapts [Chae (2004a)](https://earthshine.thejll.com/wp-content/uploads/imported-media/documents/1318584261.pdf)
to camera roll. SIFT matches and RANSAC determine translations, rotations
(−89.28° to +70.90°) and isotropic scales relative to IMG_8111.
The median of the 29 inlier median distances is 1.36 Bayer units (2.72 raw
pixels). Geometry stays fixed. The model adds the log scene sampled at the
transformed coordinate, log detector gain and log frame brightness.
Discard isolated scene samples with projected occupancy below 2.5.
Weighted bilinear backprojection estimates the scene. Mean weighted
residuals update log gains and frame levels with zero-mean constraints.

The following choices extend the original iteration.

- Compute green signal S with a Gaussian of width 0.85 cells. Contrast C
  is its 3 × 3 local range divided by max(S, 20 ADU). The initial empirical
  weight is clip(S/240, 0.1, 1)^1.5 / (1 + (C/0.15)^2).
- After 20 and 60 iterations, divide the initial weight by
  1 + (log residual / 0.10)^2 to reduce the influence of outliers.
- Penalise local differences in log gain with a 7 × 7 Gaussian kernel of
  width 1.25 cells and strength 2 relative to a unit-weight observation.
  Only measured neighbours contribute. The last log-gain update after
  320 iterations was below 4.7e-7 RMS in all four full-data fits.

## Products

- chae_diagnostics.png shows the maps, radial profiles and G1 wall test.
- chae_flat.fits contains geometric-mean-one gains in NumPy order
  (4, 238, 357). NFRAMES gives accepted counts, OLDCOUNT the original
  counts and SUMW the final data weights summed without the penalty.
  TRAIN24 and FIXED24 contain the two validation flats. SPLITLOG contains
  the centred odd/even log ratio times 100. Fits require at least four
  observations per reported cell.
- wall_corrected.fits is local. It contains dark-subtracted, gain-divided
  means in ADU, in NumPy order (30, 4, 238, 357), including the target.
  Unusable blocks are NaN. Frame brightness factors remain in the data.
- illumination.csv lists the full-data frame factors. registration.csv and
  transforms.npy give the geometry in half-resolution Bayer coordinates.
  summary.csv, validation.csv and convergence.csv record the wall test
  and numerical checks. extended_validation.csv reports all eligible
  cells, the cells added to the test and the central disc separately.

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
