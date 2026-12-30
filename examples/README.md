# Worked example — Canon EOS 450D, 28 December 2026

This example uses **Peter's real data**, not a synthetic simulation. Once CHAE
is installed, run from the repository root:

```bash
python examples/replay_450d.py
```

No RAW files, camera, ExifTool invocation or external download are needed
for this replay. It fits the archived preprocessed data and independently
calculates the held-out prediction errors, rather than loading a previously
fitted flat. A successful replay exits 0 when it matches the reference,
even when the scientific quality gate correctly rejects the candidate.

## Provenance and scope

The original experiment used 30 RAW exposures, ISO 1600 and 1/125 s, with
translations and camera roll, plus 16 capped matched dark frames. See
[the original reduction](../results/20261228/README.md) for the full methods,
historical FITS and diagnostics. The bundled 2.7 MB NPZ is a derived,
coarse representation of the archived dark-subtracted Bayer image cube and
its measured similarity transforms, with no EXIF, serial numbers or
absolute file paths. It contains four CFA planes on a 59 × 89 grid,
weights, the fixed 24-training/6-held-out split from the original experiment,
and fit settings. No fitted gains are stored in the input.

The generator `build_450d_example.py` combines 4 × 4 original 12-photosite
cells (requiring at least 13 valid cells), crops the incomplete right/bottom
blocks, and transforms coordinates to account for the original two-photosite
left crop. Each coarse cell spans 48 × 48 photosites. It can regenerate the
bundle from the locally retained original `build/chae/cells.npz` and
`results/20261228/transforms.npy`:

```bash
python examples/build_450d_example.py /path/to/cells.npz \
  results/20261228/transforms.npy /path/to/new_example.npz
python examples/replay_450d.py --data /path/to/new_example.npz
```

The example exercises the current portable photometric solver, not the
current RAW decoder, master-dark creation or registration. The legacy
registration maps were measured relative to a training exposure. The
original full-resolution RAW data are archived separately, not in Git.

## Verified numerical result

Run twice on Monster2 on 30 December 2026; both runs gave the same result.
Median per-frame errors on the six withheld exposures, in percent:

| Bayer plane | Unity RMS | Fitted RMS | Unity median abs. | Fitted median abs. | Split half-difference |
|---|---:|---:|---:|---:|---:|
| R | 13.64 | 13.65 | 2.04 | 1.31 | 0.63 |
| G1 | 12.47 | 12.43 | 1.90 | 1.23 | 0.69 |
| G2 | 12.28 | 12.24 | 1.87 | 1.17 | 0.70 |
| B | 13.84 | 13.81 | 2.47 | 1.89 | 0.93 |

The fit reduces typical absolute prediction errors, but RMS is essentially
unchanged. All four planes **fail** the provisional internal quality gate.
The earlier smooth-wall subset (the historical reduction, at finer sampling)
showed better RMS: e.g. G1 3.01% (unity) to 2.54% (fitted), but this is
not evidence of an accurate full-field flat. The differently sampled and
weighted experiments are not directly comparable. Scene discontinuities,
parallax/registration errors and nonuniform illumination are possible
contributors to the high RMS; the data do not establish which dominates.

For Chris's Canon 1500D, repeat the acquisition with a stable, distant matte
scene, matched darks, substantial rolls, and independent uniform-source
flats. Use the normal `chae` RAW workflow in the main README and inspect
`report.json`; do not adopt the 450D gain for another camera.

