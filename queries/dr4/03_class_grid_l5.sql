-- DR4 class split using BP/RP-spectrum-only DSC-Specmod probabilities from ap_class (NOT gaia_source's combmod,
-- which folds in astrometry via DSC-Allosmod -> circular for proper-motion statistics).
-- VERIFY in the archive table browser: gaiadr4.ap_class column names classprob_dsc_specmod_{quasar,galaxy,star}.
-- Run date: ____  Job ID: ____
SELECT hpx5, cls, gbin,
  COUNT(*) AS n, COUNT(pmra) AS n_ast,
  SUM(parallax) AS s_plx, SUM(parallax*parallax) AS s_plx2,
  SUM(pmra) AS s_ra, SUM(pmra*pmra) AS s_ra2, SUM(pmra*pmra*pmra) AS s_ra3, SUM(pmra*pmra*pmra*pmra) AS s_ra4,
  SUM(pmdec) AS s_de, SUM(pmdec*pmdec) AS s_de2, SUM(pmdec*pmdec*pmdec) AS s_de3, SUM(pmdec*pmdec*pmdec*pmdec) AS s_de4,
  SUM(pmra*pmdec) AS s_rade,
  SUM(1/(pmra_error*pmra_error))  AS w_ra, SUM(pmra/(pmra_error*pmra_error))   AS wx_ra,
  SUM(1/(pmdec_error*pmdec_error)) AS w_de, SUM(pmdec/(pmdec_error*pmdec_error)) AS wx_de,
  SUM(phot_g_mean_mag) AS s_g, SUM(bp_rp) AS s_c, SUM(astrometric_excess_noise) AS s_aen
FROM (
  SELECT GAIA_HEALPIX_INDEX(5, g.source_id) AS hpx5,
    CASE WHEN a.classprob_dsc_specmod_quasar > 0.5 THEN 'qso'
         WHEN a.classprob_dsc_specmod_galaxy > 0.5 THEN 'gal'
         WHEN a.classprob_dsc_specmod_star   > 0.5 THEN 'star'
         ELSE 'none' END AS cls,
    CASE WHEN g.phot_g_mean_mag < 19 THEN 'bright' ELSE 'faint' END AS gbin,
    g.parallax, g.pmra, g.pmdec, g.pmra_error, g.pmdec_error, g.phot_g_mean_mag, g.bp_rp, g.astrometric_excess_noise
  FROM gaiadr4.gaia_source AS g
  LEFT JOIN gaiadr4.ap_class AS a ON a.source_id = g.source_id
  WHERE g.ruwe < 1.4 OR g.ruwe IS NULL
) AS t
GROUP BY hpx5, cls, gbin
