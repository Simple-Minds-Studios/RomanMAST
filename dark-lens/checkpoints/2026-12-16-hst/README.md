# Dark Lens Initiative / BH-001 — December 16, 2026: HST checkpoint

Bart Salazar and Brad Devowe — Simple Minds Studios. RomanMAST / LensBridge research extension.

**Scope:** exploratory, reproducible-method development using published archival observations of OGLE-2011-BLG-0462 / MOA-2011-BLG-191. No new black hole discovery, independent mass recovery, or validated sub-milliarcsecond precision is claimed. No institutional endorsement implied.

## Major stages

1. Archive bridge: earlier RomanMAST demonstrations assembled 10,560 observations of OGLE-2016-BLG-1190 and 10,728 observations of OGLE-2016-BLG-1093. Provenance and original bytes are the foundation.
2. BH-001 original OGLE photometry: 3,718 observations; early point-lens fit tE=147.724 days. Annual parallax/noise/profile experiments preserve a short timescale. Revised extended photometry has not been obtained. See [earlier checkpoint](../2026-12-16.md).
3. Published HST astrometry and joint exploratory modeling: 42 scalar coordinates; J01 fit implied 2.483 solar masses, inconsistent with published 7.15 ± 0.83. Not a physical measurement; orientation, timing and model/data issues remain.
4. J03 synthetic and sensitivity tests: 400 baseline Monte Carlo simulations, 2,000 sensitivity cases, 20,000 optimizer starts; benchmark-mass recovery within 20% at nominal noise was 85%. See [J03-D](../J03-D-2026-12-16.md).
5. J03-E: alternative image-plane and 3D trajectory forward algebra. Four noiseless cases and 40/400 noisy cases; max discrepancies 1.226e-13 mag and 1.621e-14 mas; 400/400 selected fits reported success. Shared coordinate, ephemeris, timing and physics conventions limit independence. [Summary and source hashes](results/J03-E-summary.json).
6. J04 C2–C5B: nine calibrated HST/WFC3 UVIS2 FLC images from 2011-08-08, 4 F606W / 5 F814W. C4 checksum and WCS localization, C5A conservative DQ inspection, C5B candidate-star catalog (54 detections, 7 candidate IDs, T00/N01 present in all nine). T00 is a provisional positional identification.
7. J04 C5C: joint two-star Gaussian/Moffat comparison. All 81 starts reported success. Median double-Gaussian to double-Moffat centroid difference 0.02559 px (~1.024 mas using nominal 40 mas/px).
8. J04 C6A/B/C: standard STScI empirical PSF calibration, 56 fiducial planes per filter, UVIS2 chip verification and detector offsets. Standard empirical ePSF reduced median reduced chi-square from 36.39 to 4.71 (matched masks versus Moffat); all 9 improved.
9. J04 C6D: reference-selected focus-diverse calibration; 144 training and 72 held-out stellar measurements, 69/72 individually improved and median holdout score improved in every exposure. All nine target fits improved, median reduced chi-square from 4.71 to 2.70; median target shift 0.214 mas nominal. 7/9 selections completely stable during leave-one-training-star-out; 2 alternate between adjacent planes. No edge state selected. Not a measurement of astrometric accuracy.
10. J04 C7B: distortion-correction and expanded field-star catalog script prepared, synthetic round-trip self-test passed. Real execution not yet verified. Next: inspect real calibration maps, register common stars without target, test same-epoch repeatability, acquire and process additional epochs.

## Matched-mask model comparisons

| Model | Median reduced chi-squared |
|---|---:|
| Double Gaussian | 106.83 |
| Double Moffat | 36.39 |
| Standard ePSF | 4.71 |
| Focus-selected ePSF | 2.70 |

All nine images are from a single epoch. Reduction in residuals does not independently establish the lensing displacement, error model, target identity or black hole mass.

## Reproduction layout

The scripts are archived as delivered; their default working root is ~/Downloads. Keep scripts together, use --root to select a different working root where supported. Use verified original FLC files in BH-001-J04-C2 and the corresponding uploaded results in the directory names referenced in each script. The archive below preserves JSON/CSV results and scripts; no original FITS, paper tables, private communications or diagnostic images. The filenames of the acquisition and catalog files have been normalized for this checkpoint. For C7B, retrieve STDGDC F606W/F814W files into BH-001-J04-C7A. Not a complete end-to-end reproducibility package: earlier scripts and some source/output files remain unarchived; the full J03-E case files are retained separately and summarized here. Synthetic checks are not real instrument validation.

Calibration sources:
- https://www.stsci.edu/hst/instrumentation/wfc3/data-analysis/psf
- https://www.stsci.edu/~jayander/HST1PASS/LIB/PSFs/STDPSFs/WFC3UV/
- https://www.stsci.edu/~jayander/HST1PASS/LIB/PSFs/STDPBFs/WFC3UV/
- https://www.stsci.edu/~jayander/HST1PASS/LIB/GDCs/STDGDCs/WFC3UV/

See [source and result checksums](SHA256SUMS.txt).
