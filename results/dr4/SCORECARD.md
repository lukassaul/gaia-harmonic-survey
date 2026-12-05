# DR4 confirmation scorecard

Predictions: PROTOCOL.md section 7, approved final in commit 35d2422 before DR4 was opened.
Scored by `explore/dr4_predictions.py`; full numbers in `predictions_scored.json`.

| # | Prediction | Verdict | Key numbers |
|---|---|---|---|
| P1 | Sagittarius strip persists; PM member fraction 0.28-0.30 +/- 0.05 | PASS (borderline) | colour contrast -0.93 (DR3) -> -1.40 (DR4); f_ra 0.350 (at the 0.35 edge), f_de 0.306 |
| P2 | Same outlier locations (bulge, anticentre/Perseus, Orion-Mon-CMa, Cygnus X, LMC, SMC) | PASS | all six found in DR4 (odd-part + shared-mode residuals, as written) |
| P3 | Shared modes 1, 2, 5 reappear (r > 0.8) | FAIL | mode 1 r=0.90, mode 2 r=0.89, mode 5 r=0.61 |
| P4 | Scanning-law mode 7 changes (best r < 0.5) | FAIL (narrowly) | best r = 0.511; scanning-law maps DR3 vs DR4 r = 0.77 |
| P5 | Far/faint parallax lobes: different shape, smaller amplitude | FAIL | shape differs (r=0.30) but low-l power is 7.0x LARGER in DR4 |
| P6 | Near/faint parallax selection lobes weaker | FAIL | low-l power 5.2x LARGER in DR4 |
| P7-P9 | Quasar glide, scanning-sector excess, clean sector | PENDING | DR4 quasar aggregate not yet downloaded |
| Generic | Flag DR4-DR3 difference features (robust z > 5, >= 4 pixels) | NOT INFORMATIVE | 1529 features in 157 of 174 maps: the threshold, set without a noise model for differences, flags systematic release-to-release changes almost everywhere |

Notes
- P2: a first operational check using only the shared-mode residuals found 4/6; section 7 specifies odd-part and
  shared-mode residuals, and with both all six are found in DR3 and DR4. Both versions are in the script.
- Thresholds for P2, P5, P6 were not numerical in section 7; the operational criteria used are printed in the JSON.
- Failures are reported as failures. Any investigation of why P5/P6 failed is post hoc and labelled as such.
