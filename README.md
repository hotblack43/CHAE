# CHAE — Camera-independent Bayer self-calibration

CHAE estimates relative large-scale detector/lens sensitivity from overlapping
RAW exposures of a static scene, using a weighted Chae-style joint scene,
detector-gain and frame-illumination fit. The four Bayer phases (R, G1, G2, B)
are fitted separately, in native sensor coordinates, after subtracting a
matched master dark.

**Experimental research software.** A positive gain map is not evidence that
it is a valid flat: the software reserves whole exposures for validation,
compares against a unity flat, reports split-fit repeatability, and labels a
candidate rejected when its internal checks fail. It does not yet establish
absolute accuracy. The historical Canon 450D experiment is preserved below.

## Quick start (e.g. Canon EOS 1500D)

Install Python 3.10+ and [ExifTool](https://exiftool.org/). On Ubuntu:
`sudo apt install libimage-exiftool-perl python3-venv`. On other platforms,
install ExifTool and make `exiftool` available on PATH.

Clone the repository, then create an isolated Python environment:

```bash
git clone https://github.com/hotblack43/CHAE.git
cd CHAE
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
```

### First run: a real-data worked example

Before processing your own exposures, run the included Canon 450D example:

```bash
python examples/replay_450d.py
```

It uses a compact 2.7 MB dark-subtracted, pre-registered dataset from our
30-light, 16-dark experiment (24 training, six withheld), and recomputes
the photometric fit. It was run twice and reproduced its numerical result.
The typical absolute errors fall from 1.87–2.47% to 1.17–1.89%, but the
overall RMS does not improve enough and the candidate is correctly rejected.
The earlier smooth-wall test is documented below. See
[the worked example and expected results](examples/README.md).
No original RAW files or external downloads are needed for the replay.
For a new camera use the RAW workflow below.

On Windows use PowerShell's `.venv\Scripts\Activate.ps1` rather than
`source`. Use appropriate local paths. The current repository is private;
collaborators need access or an authorised source copy.

Prepare separate folders containing **only** the intended RAW files:

- **lights/**: 25–40 overlapping exposures of a stable, textured, matte
  scene, with translation and substantial camera roll (preferably 30–90°).
  Avoid moving objects, nearby 3-D structures, clouds, changing sunlight,
  saturated areas and motion blur. Use a tripod or a short exposure.
- **darks/**: at least five, preferably 16–30, capped exposures using the
  same body, ISO, exposure time and camera processing settings. Ideally
  match camera temperature. No illumination.
- **flats/** (optional): at least three independently acquired conventional
  flats with a genuinely uniform source, same body, lens, aperture, focal
  length, ISO and focus as lights. If their exposure time differs, supply
  corresponding capped frames in **flat-darks/** (at least five).

Use RAW only, not demosaiced TIFF/JPEG. Lock manual focus, aperture, focal
length, ISO and exposure for the light sequence; disable in-camera noise
reduction, automatic lens corrections and auto lighting settings. Take a
repeat at the initial pointing every few frames to monitor illumination.
Focus distance and several in-camera settings may not be recorded in EXIF:
the operator must verify them.

Run:

```bash
chae --lights /path/to/lights --darks /path/to/darks --output /path/to/run1
```

If conventional flats were acquired at a different exposure:

```bash
chae --lights /path/to/lights --darks /path/to/darks \
  --flats /path/to/flats --flat-darks /path/to/flat-darks --output /path/to/run2
```

Without a separate flat-dark folder, conventional flats must use the same
exposure as the scene sequence. No camera-specific filenames or paths are
required. Typical RAW extensions are accepted, but only formats and ordinary
2×2 Bayer mosaics that the installed LibRaw/rawpy decoder supports. RGB,
X-Trans, monochrome and already processed images are not supported.

The first version uses a 24×24 photosite grid by default. Override with
`--cell 12` only if memory allows; the program guards against excessive
array sizes. Use `--scratch /existing/scratch` to place temporary dark
arrays on a large data disk. Use a fresh output directory for each run;
temporary arrays are removed automatically. The input RAWs are never
modified or deleted.

On Monster2, use `/mnt/EXOS26/CHAE/data` for RAW datasets and
`/mnt/EXOS26/CHAE/scratch` for computation, with run outputs on EXOS26.

## Automatic checks

- EXIF camera, serial (where present), ISO, exposure, optics and reported
  processing consistency. Warnings for missing serial/temperature/settings
  and temperature spread. Reject incompatible native sensor geometry,
  CFA pattern and RAW black/white levels.
- Median matched dark including the black pedestal, with hot/unstable
  photosite mask. Subtract it exactly once.
- Native CFA binning; per-phase saturation and low-signal masks.
- SIFT feature matches, robust homographies, spatial coverage thresholds,
  a connected training graph and global bundle optimisation. Reject
  insufficiently matched frames; geometry is derived independently of
  the photometric fit. Motion blur and parallax can still survive these
  checks.
- Joint weighted log-space solution of scene, detector gain and relative
  scalar illumination; robust residual reweighting and a modest smoothness
  penalty. Arbitrary frame-dependent illumination gradients are *not*
  fitted: they are severely degenerate with detector sensitivity.
- Held-out images selected before fitting, with a scalar brightness
  adjustment estimated on a disjoint spatial subset of each held-out image.
  Compare identical remaining pixels between the unity and gain models.
  Held-out geometry is aligned only to training images.
- Two independent subsets of the training exposures for repeatability.
  A provisional internal gate requires adequate supported coverage, at
  least three test images, meaningful RMS improvement (5% relative),
  no increase in median absolute errors, improvement in at least two
  thirds of test images, sufficient split support and <=2% median split
  half-difference, and >=25° roll diversity in each plane. These thresholds
  are engineering defaults, not a calibrated hypothesis test.

## Outputs and interpretation

| File | Meaning |
|---|---|
| `report.json` | Settings, rejection/pass status, per-plane validation, repeatability, warnings and optional conventional-flat comparison |
| `candidate_flat.fits` | Relative gain (R,G1,G2,B), native visible sensor block grid, NaN where unsupported |
| `master_dark.fits` | Full native RAW-size median dark including bias, MASK and DARKMAD extensions |
| `validation.csv` | RMS and median absolute prediction errors on held-out frames, same support for unity and gain |
| `registration.json`, `transforms.npy` | Rejected frames, feature/geometry diagnostics and transforms in native Bayer-unit coordinates |
| `illumination.csv` | Relative frame-level estimates, not absolute illumination measurements |
| `input_manifest.json`, `convergence.json` | Input settings, actual split, and convergence information |

The FITS HDUs NFRAMES and SUMW describe support. REPEAT is half the
absolute difference of centred split-fit log gains, in percent; it is
**not** a formal pixel-wise standard error. CONVENTIONAL and LOGDIFF
are included when optional uniform-source flats are supplied. The latter
is the centred log difference in percent. Compare the independent flats
quantitatively; agreement is necessary but does not prove correctness
if the source is non-uniform.

The gain is normalised on supported cells, not an inverse correction.
To correct a linear image, subtract a matching dark and divide by the
gain at the corresponding CFA phase and detector coordinate. The candidate
is a **binned broad-scale map**, not yet a full individual-photosite PRNU,
dust-speck or science-grade flat-field application tool. Do not silently
interpolate unsupported cells or assume an unsampled border is calibrated.
A full-resolution interpolation/application utility is future work.

CLI exit codes: 0 = completed and passed the provisional internal gate;
2 = completed but failed one or more internal checks (inspect the report,
do not adopt the candidate); 1 = stopped due to incompatible or inadequate
data/error. Scientific acceptance still needs an independent uniform-source
test. No Canon EOS 1500D data have been tested yet.

## Tests

```bash
python -m unittest discover -s tests -v
```

The tests cover alternate Bayer orientation and dimensions, mismatched
metadata, integer and bilinear sampling, injected gains with rotations and
held-out exposures, invariance to corrupted holdout brightness, and full
synthetic pipeline output (including matched separate flat darks). Synthetic
end-to-end testing mocks RAW/EXIF decoding and registration; real RAW
ingestion and registration are checked separately.

30 December 2026 verification: all seven automated tests passed on Monster2,
including actual OpenCV registration of a simulated rotated/shifted scene.
The 27 December outdoor Canon 450D dataset (21 original RAWs) decoded with
the correct native 2856 × 4290 RGGB layout. Its deliberately unmatched
short darks were correctly rejected by the normal metadata gate. A separate
bias-only geometry smoke test registered 14/21 images (12 training and two
held out); this fails the minimum three registered holdouts and does not
constitute a valid calibration. No RAW images are shipped in this commit.

## Historical experiment: Canon EOS 450D, 28 December 2026

The original experiment estimates the large-scale response from 30
overlapping, rotated exposures of a structured indoor scene. The four Bayer
phases were fitted separately after subtracting a master dark made from
16 capped frames. The output grid measures 357 × 238 cells.

[Reduction and tests](results/20261228/README.md) ·
[Relative gains, counts and weights (FITS)](results/20261228/chae_flat.fits) ·
[Comparative literature review](Chae_review.pdf)

![Four response maps and held-out predictions](results/20261228/chae_diagnostics.png)

![Central response, data weights and repeatability](results/20261228/centre_diagnostics.png)

The **legacy scripts at repository root are unchanged**. They expect
`../IMAGES_CANON/captures/selfcal-20261228/` with the original CR2 files,
`frames.csv` and the `darks/` subdirectory including its transfer log.
Install dcraw and ExifTool and use Python with NumPy, SciPy, Astropy, OpenCV
and Matplotlib. The reduction notes give the commands used on pth-13.
Run `make_master_dark.py` first to rebuild the local master if necessary.
The original exposures, master dark, corrected cube, downloaded papers and
intermediate arrays remain local. Historical FITS, review and validation
tables in the repository are unchanged; they are not calibration products
for any other camera.
