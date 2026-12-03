-- DR3 spectrum-selected quasar candidates, sky chunk 4/4 (HEALPix base faces 9-11).
-- Selection uses NO proper-motion information: DSC-Specmod P(quasar) > 0.5 (BP/RP spectra only),
-- plus parallax consistent with zero (|plx| < 3 sigma) to remove nearby stars. Grouped by probability decile
-- (ptier = FLOOR(10*P): 5..10) so the purity threshold can be chosen locally.
SELECT GAIA_HEALPIX_INDEX(4, g.source_id) AS hpx4,
  FLOOR(10*a.classprob_dsc_specmod_quasar) AS ptier,
  FLOOR(g.phot_g_mean_mag) AS gmag,
  COUNT(*) AS n,
  SUM(g.pmra) AS s_ra, SUM(g.pmra*g.pmra) AS s_ra2, SUM(g.pmdec) AS s_de, SUM(g.pmdec*g.pmdec) AS s_de2,
  SUM(1/(g.pmra_error*g.pmra_error))  AS w_ra, SUM(g.pmra/(g.pmra_error*g.pmra_error))   AS wx_ra,
  SUM(1/(g.pmdec_error*g.pmdec_error)) AS w_de, SUM(g.pmdec/(g.pmdec_error*g.pmdec_error)) AS wx_de,
  SUM(g.parallax) AS s_plx, SUM(g.parallax/(g.parallax_error*g.parallax_error)) AS wx_plx, SUM(1/(g.parallax_error*g.parallax_error)) AS w_plx
FROM gaiadr3.gaia_source AS g JOIN gaiadr3.astrophysical_parameters AS a ON a.source_id = g.source_id
WHERE a.classprob_dsc_specmod_quasar > 0.5 AND g.pmra IS NOT NULL
  AND ABS(g.parallax) < 3*g.parallax_error
  AND g.source_id >= 5188146770730811392 AND g.source_id < 6917529027641081856
GROUP BY hpx4, ptier, gmag
