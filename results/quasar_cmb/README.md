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
