-- DR4 class split from DSC-Specmod (BP/RP spectra only) via ap_class. VERIFY ap_class column names before running.
-- Flags: fq/fg/fs = 1 if P(quasar/galaxy/star) > ~0.5, else 0; NULL = unclassified.  fbright = 0 if G < 19, 1 if fainter.
SELECT GAIA_HEALPIX_INDEX(5, g.source_id) AS hpx5,
  FLOOR(a.classprob_dsc_specmod_quasar*1.999) AS fq,
  FLOOR(a.classprob_dsc_specmod_galaxy*1.999) AS fg,
  FLOOR(a.classprob_dsc_specmod_star*1.999)   AS fs,
  FLOOR(phot_g_mean_mag/19) AS ffaint,
  COUNT(*) AS n, COUNT(pmra) AS n_ast,
  SUM(parallax) AS s_plx, SUM(parallax*parallax) AS s_plx2,
  SUM(pmra) AS s_ra, SUM(pmra*pmra) AS s_ra2, SUM(pmra*pmra*pmra) AS s_ra3, SUM(pmra*pmra*pmra*pmra) AS s_ra4,
  SUM(pmdec) AS s_de, SUM(pmdec*pmdec) AS s_de2, SUM(pmdec*pmdec*pmdec) AS s_de3, SUM(pmdec*pmdec*pmdec*pmdec) AS s_de4,
  SUM(pmra*pmdec) AS s_rade,
  SUM(1/(pmra_error*pmra_error))  AS w_ra, SUM(pmra/(pmra_error*pmra_error))   AS wx_ra,
  SUM(1/(pmdec_error*pmdec_error)) AS w_de, SUM(pmdec/(pmdec_error*pmdec_error)) AS wx_de,
  SUM(phot_g_mean_mag) AS s_g, SUM(bp_rp) AS s_c, SUM(astrometric_excess_noise) AS s_aen
FROM gaiadr4.gaia_source AS g LEFT JOIN gaiadr4.ap_class AS a ON a.source_id = g.source_id
WHERE ruwe < 1.4 OR ruwe IS NULL
GROUP BY hpx5, fq, fg, fs, ffaint
