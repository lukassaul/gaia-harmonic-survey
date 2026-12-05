# Great-circle scores for every battery map

- `battery_masked_scores.csv/png`: phase-randomized nulls. **Superseded**: Gaussianized nulls reward spiky maps
  (kurtosis maps top the list), so these scores measure non-Gaussianity, not great-circle alignment.
- `battery_masked_scores_aaft.csv/png`: amplitude-adjusted surrogates (phase-randomized, rank-remapped to each map's own
  pixel values inside the mask). **Use these.** Raw maps: median 0.2, 22/174 above 3, 7 above 5, all mid-shell parallax
  and density maps with strong poles in the spin-axis zone (scanning law) or at the plane mask edge. Residual maps
  (8 shared modes removed): none above 3; the median is negative (-2.8), a calibration offset of the surrogates for
  residual maps (conservative), not a physical deficit.
