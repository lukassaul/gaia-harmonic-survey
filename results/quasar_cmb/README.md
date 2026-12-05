# CMB-style pipeline on DR3 external quasars (agn_cross_id, level 4)
Script: `explore/qso_cmb.py`. Mask |b|>30°, LMC/SMC removed, f_sky=0.49, 1.14M quasars.
- Dipole 0.145 toward (l,b)=(132°,41°): ~30x the kinematic expectation (0.0046), 82° from the CMB dipole. Ecliptic template changes nothing.
- C_ℓ thousands of sigma above Poisson at every ℓ, with a strong even-ℓ excess (ℓ=4,6,10,…).
- Counts rise with declination (north/south ≈ 1.3): compilation depth (SDSS-type footprints), not cosmology.
- Even-ℓ excess survives |b|, csc|b|, ecliptic and declination templates -> consistent with an antipodally even
  (scanning-law-like) completeness pattern plus survey footprints.
- Q–O alignment (20°) and parity numbers are not interpretable: the map is systematics-dominated, so isotropic Poisson sims are the wrong null.
Conclusion: agn_cross_id is not uniform enough for an Ellis–Baldwin / CMB-anomaly test. Next: a homogeneous Gaia-selected sample
(e.g. high-purity classprob_dsc_combmod_quasar, or the DR3 QSO candidates with a magnitude cut) with a full selection-function template set.

## Gaia-only sample (qso_candidates, DSC labels; explore/qso_cmb_gaia.py, gaia_only.json)
- DSC-joint quasars, |b|>30°, G<20 (N=272k): D = 0.120 toward (261°, 45°), 4° from the CMB dipole (G<19: 0.094, 9° away).
  Stable against |b|, csc|b| and ecliptic templates. Amplitude ~25x the naive kinematic expectation.
- Looser DSC label: direction drifts toward the Galactic centre as G gets fainter (stellar contamination).
- Counts anti-correlate with stellar density (r = -0.43). Adding log(star density) as a template moves the dipole far away, but that
  template is nearly degenerate with a dipole (stellar density has its own huge dipole), so neither fit is conclusive.
- Caveat: the 'joint' label needs Allosmod agreement, and Allosmod uses astrometry (and possibly position), so this is not strictly
  free of proper-motion or position information.
Next: forward-model a selection function (stellar density, scanning, dust) and fit the dipole jointly; compare with DR4.

## Astrometric tiers and dust (05c_qsocand_astro_l4)
- DSC-joint, G<20: dipole ~0.11 within 1-6° of the CMB direction for every parallax/PM significance cut -> not astrometrically
  detectable stellar contamination. Looser label converges toward the same direction as the cuts tighten.
- Counts correlate r = -0.84 with mean quasar BP-RP per pixel (reddening tracer, from 04_qso_l4). With colour as a template the
  dipole falls to 0.04-0.06 and moves 26-37° from the CMB. Dust/reddening is the main driver; the colour tracer itself is noisy
  and depends on the mix of quasar redshifts, so the residual (~9x kinematic) is not yet meaningful.
