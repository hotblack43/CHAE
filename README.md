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

## HOWTO — calibrate your own camera (e.g. Canon EOS 1500D)

You do **not** need Peter's images or calibration files to use CHAE. Start
with the code-only download below, then take your own RAW photos. The worked
450D example and historical FITS products are optional, not dependencies.

### 1. Install only the software

Install Git 2.25 or newer and Python 3.10 or later. Open a terminal
(Linux/macOS) or PowerShell (Windows). The repository is public; no GitHub
account is needed. The partial/sparse clone downloads the code and tests,
not the historical FITS files or the example data. An ordinary full
`git clone` also works, but downloads the archived products and their
history; use the following commands to avoid this.

**Linux / macOS**

```bash
git clone --filter=blob:none --sparse https://github.com/hotblack43/CHAE.git
cd CHAE
git sparse-checkout set chae tests
python3 -m venv .venv
.venv/bin/python -m pip install .
.venv/bin/python -m chae --help
```

**Windows (PowerShell)**

```powershell
git clone --filter=blob:none --sparse https://github.com/hotblack43/CHAE.git
cd CHAE
git sparse-checkout set chae tests
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install .
.\.venv\Scripts\python.exe -m chae --help
```

These commands assume you are in the directory where you want the CHAE
software installed. The Python dependencies are downloaded at install time.
The explicit virtual-environment Python commands avoid activation and
PowerShell execution-policy changes. The Linux workflow is tested;
the macOS and Windows commands have not been independently tested.

For processing your own RAW files, also install
[ExifTool](https://exiftool.org/). Check that `exiftool -ver` works from
your terminal.

- Ubuntu/Debian: `sudo apt install git python3-venv libimage-exiftool-perl`.
- macOS with Homebrew: `brew install exiftool`.
- Windows: install ExifTool from its official distribution, and add its
  executable directory to your PATH.

### 2. Take your own images

CHAE estimates relative sensitivity across the sensor/lens combination at
the chosen optical settings. It is not a generic flat for all lenses or
all apertures. You need:

**Scene exposures (lights): 25–40 recommended.**

1. Select RAW (CR2 on Canon 1500D), not JPEG. Use manual exposure and
   manual focus. Fix ISO, shutter speed, aperture, focal length and focus;
   tape or lock the zoom ring if necessary. Turn off in-camera long-exposure
   and high-ISO noise reduction, automatic lens corrections and auto lighting
   optimisation.
2. Choose a large, distant, flat, matte, textured scene, evenly and stably
   illuminated. A wall with stable low-contrast detail is preferable to a
   nearby room with depth, people, reflective objects or moving shadows.
   The scene need not be perfectly uniform; modest texture helps registration.
3. Choose an exposure with strong signal but no saturated pixels in the
   regions of interest. Minimise blur: use a tripod and short shutter speed
   when practical. Keep the same settings throughout.
4. Take several overlapping exposures while shifting the pointing horizontally
   and vertically, and rolling the camera around its optical axis. Aim for
   substantial overlap and a spread of roll angles (e.g. 0°, ±30°, ±60°,
   ±90° if practical). Do not just rotate successive JPEGs in software.
   Keep the same scene within the overlapping field, and avoid moving the
   camera position appreciably to minimise parallax. Return to the original
   pointing every few exposures as an illumination-stability check.
5. Reject obviously blurred, saturated or obstructed images before processing,
   but do not discard exposures based on whether their residuals are favourable.

**Capped dark exposures: 16–30 recommended (minimum five).**

Immediately before or after taking the scene exposures, fit the lens cap
(and cover the viewfinder if necessary to exclude stray light). Take RAW
images with the same camera body, ISO, shutter time and processing settings,
at approximately the same sensor temperature. Keep the lens on. CHAE
constructs the median master dark including the black pedestal and subtracts
it once; do not subtract a dark externally first.

**Independent conventional flats (optional, strongly recommended for validation).**

Take at least three RAW exposures of a genuinely uniform illuminated source,
with the same camera, lens, aperture, focal length, ISO and focus as the
scene exposures. If the shutter time differs, take at least five additional
capped darks at that shutter time. These images independently test the
recovered gain; the self-calibration itself does not require them.

### 3. Transfer and organise the RAW files

Take the memory card out of the camera or use a USB transfer. Copy the
original RAW files using the computer's file manager or another transfer
tool. Do not convert them to JPEG/TIFF. Keep original backups.

Create a project folder **outside** the Git repository; the software will
read images from there. For example, from your terminal:

**Linux / macOS**

```bash
mkdir -p "$HOME/chae-data/lights" "$HOME/chae-data/darks"
```

**Windows (PowerShell)**

```powershell
New-Item -ItemType Directory -Force "$HOME\chae-data\lights","$HOME\chae-data\darks"
```

Copy your scene RAW files into `lights` and capped RAW files into `darks`.
Do not put the same file into both folders. Do not mix exposures from other
cameras, settings or scenes. The program reads RAWs directly in each folder,
not recursively, so do not put them inside nested date folders. For a test
with conventional flats, create separate `flats` and (if needed)
`flat-darks` folders alongside the others.

Your data organisation should look like this:

```text
chae-data/
  lights/        25–40 original scene RAWs (e.g. IMG_1001.CR2)
  darks/         16–30 original capped RAWs
  flats/         optional independent uniform-source RAWs
  flat-darks/    optional capped RAWs at the flat exposure time
```

Filenames need not follow any particular convention. Typical RAW extensions
are accepted if the installed LibRaw/rawpy decoder supports the camera and
its ordinary 2×2 Bayer mosaic. RGB, X-Trans, monochrome and already processed
images are not supported. The code checks the reported camera settings and
native sensor geometry; the operator must confirm unreported settings such
as focus. No images are uploaded to GitHub by CHAE.

### 4. Run the calibration on your data

Return to the CHAE software directory created in step 1 (the directory with
`pyproject.toml`). Run one of these commands, using the data folders you
created in step 3. If you named them differently or used a different drive,
substitute your actual folder paths.

**Linux / macOS**

```bash
.venv/bin/python -m chae --lights "$HOME/chae-data/lights" --darks "$HOME/chae-data/darks" --output "$HOME/chae-data/run1"
```

**Windows (PowerShell)**

```powershell
.\.venv\Scripts\python.exe -m chae --lights "$HOME\chae-data\lights" --darks "$HOME\chae-data\darks" --output "$HOME\chae-data\run1"
```

The program creates the output directory (it must be new or empty). It
never changes or deletes the input RAWs. A default 24 × 24 photosite grid
is a broad-scale flat, not a per-photosite flat. Use `--cell 48` for a faster
first test, or `--cell 12` only if memory allows. Temporary dark stacks
can be large; `--scratch /path/to/existing/scratch` moves them to a larger
local disk. Temporary arrays are removed automatically.

For a conventional-flat comparison with a different shutter time, append
`--flats` and `--flat-darks` with their respective folders. For example,
on Linux/macOS:

```bash
.venv/bin/python -m chae --lights "$HOME/chae-data/lights" --darks "$HOME/chae-data/darks" --flats "$HOME/chae-data/flats" --flat-darks "$HOME/chae-data/flat-darks" --output "$HOME/chae-data/run2"
```

If `--flat-darks` is omitted, the conventional flats must use the same
exposure as the scene sequence. For Windows use the equivalent explicit
Python path and Windows folder paths shown above.

### 5. Check the results before using the flat

Open `run1/report.json` in a text editor. It reports whether the candidate
passed the provisional checks, along with per-phase validation errors,
coverage, split-fit repeatability, rejected exposures and warnings.
If the candidate fails, inspect `registration.json`, refine the scene
or acquisition, and repeat in a new output directory. Do not treat a
written FITS flat as proof that the calibration worked.

`candidate_flat.fits` holds the estimated relative gain, not the inverse
correction. See [Outputs and interpretation](#outputs-and-interpretation)
for the gain convention, file formats and limits. A successful scientific
calibration still needs comparison with a separately measured uniform-source
flat; passing the internal check is only provisional.

### Optional: run our real Canon 450D worked example

Skip this section if you only want to use your own data. An example is not
needed for steps 1–5. To fetch just the optional example (about 2.7 MB of
derived data, no original RAWs or FITS), run from CHAE:

```bash
git sparse-checkout add examples
```

Then run the appropriate command:

```bash
.venv/bin/python examples/replay_450d.py
```

```powershell
.\.venv\Scripts\python.exe examples\replay_450d.py
```

It recomputes the photometric fit on our own dark-subtracted,
pre-registered 30-light/16-dark experiment (24 training images, six
withheld). Expect the final line **Replay matched the reference result
(this is not scientific acceptance).** The typical absolute errors fall
from 1.87–2.47% to 1.17–1.89%, but the overall RMS barely changes and the
candidate is correctly rejected. The earlier smooth-wall test is documented
in the historical section. See [worked-example details](examples/README.md)
for provenance and the quantitative reference. The example does not test
RAW decoding, dark construction or fresh registration.

### Optional: scientific papers and comparative review

The [literature folder](docs/README.md) contains the original Chae and Xu
references, other relevant methods, our comparative review and a clear
distinction between implemented and proposed algorithms. Fetch this folder
only if you want to read the literature:

```bash
git sparse-checkout add docs
```

No papers or literature files are required to run CHAE.

### Optional: view our historical FITS and plots

Only if desired, fetch the archival products and calibration notes:

```bash
git sparse-checkout add results calibration
```

These are not needed by the software and are not suitable flats for your
camera. No original CR2 files are in the Git repository. The large original
RAWs are retained privately on our research storage, not on GitHub.

## Automatic checks

- EXIF camera, serial (where present), ISO, exposure, optics and reported
  processing consistency. Warnings for missing serial/temperature/settings
  and temperature spread. Reject incompatible native sensor geometry,
  CFA pattern. Small frame-dependent black/white level differences are allowed; large differences are rejected. Saturation is masked using the current frame’s white levels, and the master dark includes the measured pedestal.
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
constitute a valid calibration. No original RAW images are shipped in this repository; the compact example contains derived Bayer block means.

### End-to-end RAW verification (30 December 2026)

The current portable workflow completed a fresh reduction of the 30 original
450D scene CR2s and 16 matching darks at ISO 1600, 1/125 s, f/5.6 and 55 mm,
using `--cell 48`. All 30 registered; 24 trained the fit and six were held
out. All four planes had 100% supported grid coverage. Eight automated tests
also passed after correcting the frame-dependent RAW-level compatibility
check. The fresh RAW reduction is distinct from the optional preprocessed
example.

| Phase | Unity RMS (%) | Fitted RMS (%) | Unity median abs. (%) | Fitted median abs. (%) |
|---|---:|---:|---:|---:|
| R | 13.70 | 13.67 | 2.32 | 1.32 |
| G1 | 12.43 | 12.38 | 2.35 | 1.27 |
| G2 | 12.39 | 12.35 | 2.34 | 1.30 |
| B | 14.34 | 14.33 | 2.72 | 1.96 |

The code completed and correctly returned exit code 2:
`rejected_by_internal_checks`. The fitted gain reduces typical error by
about 28–46%, but not the overall RMS enough to accept the candidate.
The measured scene, illumination and geometric residuals require further
investigation; do not infer an independently validated flat from this test.
Original RAWs and fresh full-size master dark stay on our own storage.
No Canon 1500D RAW data have been tested yet.

## Historical experiment: Canon EOS 450D, 28 December 2026

The original experiment estimates the large-scale response from 30
overlapping, rotated exposures of a structured indoor scene. The four Bayer
phases were fitted separately after subtracting a master dark made from
16 capped frames. The output grid measures 357 × 238 cells.

[Reduction and tests](results/20261228/README.md) ·
[Relative gains, counts and weights (FITS)](results/20261228/chae_flat.fits) ·
[Comparative literature review](docs/Chae_review.pdf)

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
