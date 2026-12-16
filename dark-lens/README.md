# Dark Lens Initiative — BH-001
LensBridge / RomanMAST research extension · 2026-12-15
Project originated by Bart Salazar; developed with Brad Devowe, Simple Minds Studios.

## Scope
Positive control: OGLE-2011-BLG-0462 (MOA-2011-BLG-191), a published isolated black hole. This checkpoint reproduces an early photometric point-lens fit, not the black hole mass or a new discovery. No institutional affiliation or endorsement is implied.

## Acquisition and provenance
Original source: https://www.astrouw.edu.pl/ogle/ogle4/ews/2011/blg-0462/phot.dat
Acquired directly on Bart's Mac at 2026-12-15T08:12:09.616995+00:00.
SHA-256: a5068f24da1cf4edf4fadbcca2ab59d4559913c9d41761b4789ef8e60e7b96a2 (matches uploaded original bytes).
3718 rows; zero exact duplicate rows; HJD 2455260.85488–2455874.50236. Five columns: HJD, I magnitude, magnitude error, seeing, sky background. Use original phot.dat, not normalized CSV (timestamp rounding). Preserve provider attribution and check redistribution terms before publishing raw data.

## Baseline fit
Weighted magnitude-space least squares, five parameters (peak time, log timescale, log impact parameter, baseline magnitude, log source fraction), 12 starting configurations, no annual parallax. Constant brightness null uses inverse-variance weighted mean.
Recorded results:
- t0 HJD 2455763.326658975
- tE 147.72374689197895 days
- u0 0.0042975585734207405
- baseline 16.39606465087839 mag
- source fraction 0.07816008395050353
- chi2 20659.470108096008; null chi2 74158847.12764737
- reduced chi2 5.564091060623756 (3713 degrees of freedom)
- optimizer reported success
- median magnitude error 0.007

The result agrees numerically with the early OGLE archive estimate (147.724 days); this is not a precision claim. Elevated reduced chi2 indicates model inadequacy and/or uncertainty issues. The later published combined analysis reports 273.1 days; different data coverage and modeling prevent attributing the discrepancy solely to parallax.

## Latest research checkpoint — 2026-12-16
See [the December 16 HST checkpoint](checkpoints/2026-12-16-hst/README.md) for verified uploaded first-epoch Hubble image-processing results through focus validation (C6D), archived scripts, checksums, and the prepared/unexecuted C7B distortion-correction script. Earlier [joint-fit and Monte Carlo checkpoint](checkpoints/2026-12-16.md) and [J03-D sensitivity results](checkpoints/J03-D-2026-12-16.md) remain historical evidence. Independent benchmark mass recovery remains outstanding.

## Original baseline next steps (historical)
Fit annual parallax with independently initialized parameters and compare residuals, uncertainty, degeneracies and model selection. Extend photometry and incorporate Hubble astrometry before inferring physical mass. Test controls and false positives before screening unknown events. No candidate search or new discovery has occurred.

## References
OGLE original data URL above; Sahu et al. (2025), ApJ 983, 104, https://doi.org/10.3847/1538-4357/adbe6e (published benchmark; bibliographic details should be checked before formal publication).
