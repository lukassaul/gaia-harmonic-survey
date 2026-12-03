-- DR3 class split from DSC-Specmod (BP/RP spectra only), stored in gaiadr3.astrophysical_parameters.
-- Flags: fq/fg/fs = 1 if P(quasar/galaxy/star) > ~0.5, else 0; NULL = unclassified.  fbright = 0 if G < 19, 1 if fainter.
-- Sky chunk 4/4: HEALPix base faces 9-11. Inner join (classified sources only); split to avoid archive OOM.
SELECT GAIA_HEALPIX_INDEX(5, g.source_id) AS hpx5,
  FLOOR(a.classprob_dsc_specmod_quasar*1.999) AS fq,
  FLOOR(a.classprob_dsc_specmod_galaxy*1.999) AS fg,
  FLOOR(a.classprob_dsc_specmod_star*1.999)   AS fs,
  FLOOR(g.phot_g_mean_mag/19) AS ffaint,
  COUNT(*) AS n, COUNT(g.pmra) AS n_ast,
  SUM(g.parallax) AS s_plx, SUM(g.parallax*g.parallax) AS s_plx2,
  SUM(g.pmra) AS s_ra, SUM(g.pmra*g.pmra) AS s_ra2, SUM(g.pmra*g.pmra*g.pmra) AS s_ra3, SUM(g.pmra*g.pmra*g.pmra*g.pmra) AS s_ra4,
  SUM(g.pmdec) AS s_de, SUM(g.pmdec*g.pmdec) AS s_de2, SUM(g.pmdec*g.pmdec*g.pmdec) AS s_de3, SUM(g.pmdec*g.pmdec*g.pmdec*g.pmdec) AS s_de4,
  SUM(g.pmra*g.pmdec) AS s_rade,
  SUM(1/(g.pmra_error*g.pmra_error))  AS w_ra, SUM(g.pmra/(g.pmra_error*g.pmra_error))   AS wx_ra,
  SUM(1/(g.pmdec_error*g.pmdec_error)) AS w_de, SUM(g.pmdec/(g.pmdec_error*g.pmdec_error)) AS wx_de,
  SUM(g.phot_g_mean_mag) AS s_g, SUM(g.bp_rp) AS s_c, SUM(g.astrometric_excess_noise) AS s_aen
FROM gaiadr3.gaia_source AS g JOIN gaiadr3.astrophysical_parameters AS a ON a.source_id = g.source_id
WHERE (g.ruwe < 1.4 OR g.ruwe IS NULL) AND g.source_id >= 5188146770730811392 AND g.source_id < 6917529027641081856
GROUP BY hpx5, fq, fg, fs, ffaint
