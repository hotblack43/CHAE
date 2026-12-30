# CHAE literature and method notes

This directory is **optional**. None of the papers or review files is needed
to run CHAE. A sparse checkout can obtain this folder with:

    git sparse-checkout add docs

## Start with these three references

1. **Jongchul Chae (2004a)**, *Flat-fielding of solar Hα observations using
   relatively shifted images*, Solar Physics 221, 1–14.
   [DOI](https://doi.org/10.1023/B:SOLA.0000033357.72303.89) ·
   [Full PDF on Peter's Earthshine site](https://earthshine.thejll.com/wp-content/uploads/imported-media/documents/1318584261.pdf).
   The principal source for our joint log-space fit of the scene, detector
   gain and scalar frame illumination.
2. **Hans Gleisner & Peter Thejll (2008)**, *Gain calibration of an
   earthshine monitoring instrument. I. Evaluation of the Chae method*,
   DMI Scientific Report 08-02.
   [Full PDF from DMI](https://www.dmi.dk/fileadmin/Rapporter/SR/sr08-02.pdf).
   Especially relevant to broad gain gradients and the degeneracy between
   translations and fitted light levels. The copyright is held by DMI.
3. **G.-G. Xu, S. Zheng, G.-H. Lin & X.-F. Wang (2016)**,
   *Flat-fielding of solar Hα observations based on the maximum correntropy
   criterion*, ApJ 827, 137.
   [Free full text and PDF](https://doi.org/10.3847/0004-637X/827/2/137).
   A robust alternative to the KLL pairwise least-squares method. The AAS
   publisher marks this free-to-read article all rights reserved.

## What is actually implemented?

| Method or idea | Status in CHAE |
| --- | --- |
| Chae (2004a): scene, gain and frame brightness fitted jointly in log space | Implemented, with native Bayer planes, masks, bilinear projection and externally measured transforms |
| Matched master dark, robust observation reliability, mild spatial regularisation and whole-image holdouts | Our extensions; see `chae/raw.py`, `chae/core.py`, `chae/pipeline.py` |
| Xu (2016): maximum correntropy criterion (MCC) | Reviewed, **not implemented**; a candidate for a controlled comparison |
| KLL and faster KLL variants | Reviewed, not interchangeable with our current solver |
| Ding et al. (2022): rotation-based KLL in polar coordinates | Relevant to acquisition geometry, not implemented as Ding's algorithm |

Our current reweighting at iterations 20 and 60 is
`w = w_base / (1 + (r/0.10)**2)`, where `r` is a log-intensity residual.
This is Cauchy-like robust weighting, not Xu's Gaussian-kernel correntropy
criterion, and not cross-entropy. The weights downweight large residuals
but cannot by themselves resolve scene evolution, nonuniform illumination
or missing geometric constraints. A fair MCC comparison needs the same
training/held-out frames, masks, geometry, dark correction and regularisation,
and an injected known gain or independently measured conventional flat.

## Further references

| Paper | Why it matters |
| --- | --- |
| [Chae (2004b), Solar Physics 221, 15–21](https://doi.org/10.1023/B:SOLA.0000033359.96272.ae), *Flat-fielding of solar magnetograph observations using relatively shifted images* | Polarisation-dependent solar detector response; the companion paper, not the general Bayer implementation. |
| [Kuhn, Lin & Loranz (1991), PASP 103, 1097](https://articles.adsabs.harvard.edu/pdf/1991PASP..103.1097K) | Foundational pairwise displaced-image gain estimation. |
| [Fixsen, Moseley & Arendt (2000), ApJS 128, 651](https://arxiv.org/abs/astro-ph/0002260) | Joint gain, scene and offset estimation, with calibration covariance. |
| [Arendt, Fixsen & Moseley (2000), ApJ 536, 500](https://arxiv.org/abs/astro-ph/0002258) | Dither geometry and design for constraining large-scale gain. |
| [Toussaint, Harvey & Toussaint (2003), AJ 126, 1112](https://doi.org/10.1086/376846) | Overrelaxation and fractional shifts in KLL. |
| [Dalrymple, Bianda & Wiborg (2003), PASP 115, 628](https://doi.org/10.1086/374725) | Orthogonal scans of extended sources. |
| [Wachter & Schou (2009), Solar Physics 258, 331](https://doi.org/10.1007/s11207-009-9406-x) | Recovery of small-scale flat structure from solar rotation. |
| [Wülser et al. (2018), Solar Physics 293, 149](https://doi.org/10.1007/s11207-018-1364-8) | IRIS flight calibration; practical use of Chae and averaging independent sequences to suppress residual scene structure. Open access, CC BY 4.0. |
| [Gao et al. (2020), Solar Physics 295, 12](https://doi.org/10.1007/s11207-020-1583-7) | Complementary image stitching to constrain edges. |
| [Li et al. (2021), RAA 21, 121](https://www.raa-journal.org/issues/all/2021/v21n5/202203/P020220324604653100993.pdf) | Lyman-alpha solar telescope flat calibration, resolution and scene evolution. |
| [Ding et al. (2022), Frontiers in Physics 10, 1048835](https://doi.org/10.3389/fphy.2022.1048835) | Roll geometry and polar-coordinate transformation. [PDF included here](papers/Ding_2022_rotated_flatfields.pdf). |
| [Song et al. (2022), RAA 22, 105001](https://www.raa-journal.org/issues/all/2022/v22n10/202210/P020221024408427962177.pdf) | Post-hoc flat estimation with assumptions about azimuthal scene structure. |
| [Jin et al. (2025), Solar Physics 300](https://doi.org/10.1007/s11207-025-02435-x) · [arXiv preprint](https://arxiv.org/abs/2503.15094) | Small pointing jitter used to refine a pre-existing average flat; not an independent broad-scale vignetting solution. |

## Our comparative review

[Chae_review.pdf](Chae_review.pdf) and [LaTeX source](Chae_review.tex)
are the original 28 December 2026 comparative review and proposed experiment.
It predates the subsequent matched-dark RAW run. Some links inside the
historical PDF refer to then-local paper files; the public links in this
directory supersede those local links. See the main README for the latest
validation results, including the rejected full-field candidate.

## Obtain personal copies (optional)

Only papers with confirmed permission for redistribution are included in this
public repository. A paper being free to read is not necessarily permission
to republish it. For the other references, follow the original source links.
For convenience, the optional downloader can retrieve a selected publicly
accessible PDF into the **git-ignored** `docs/local-papers/` directory;
it never runs during installation or calibration.

    python docs/download_paper.py --list
    python docs/download_paper.py chae2004a
    python docs/download_paper.py xu2016
    python docs/download_paper.py gleisner2008

Use your Python command (e.g. `python3` on Linux/macOS, `py -3` on Windows).
Some publishers require a browser to open a PDF; in that case the downloader
reports the source URL without attempting to bypass access controls.
