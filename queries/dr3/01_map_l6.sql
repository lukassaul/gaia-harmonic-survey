-- DR3 blind all-source map, HEALPix level 6. Totals and templates (density, colour, scanning law, jitter).
-- No CASE: the archive's ADQL parser does not support it.
SELECT GAIA_HEALPIX_INDEX(6, source_id) AS hpx6,
  COUNT(*) AS n,
  SUM(phot_g_mean_mag) AS s_g, SUM(phot_g_mean_mag*phot_g_mean_mag) AS s_gg,
  COUNT(bp_rp) AS n_c, SUM(bp_rp) AS s_c, SUM(bp_rp*bp_rp) AS s_cc,
  SUM(astrometric_n_good_obs_al) AS s_nobs, SUM(visibility_periods_used) AS s_vis,
  COUNT(ruwe) AS n_ruwe, SUM(ruwe) AS s_ruwe, SUM(ruwe*ruwe) AS s_ruwe2,
  SUM(astrometric_excess_noise) AS s_aen, SUM(astrometric_excess_noise*astrometric_excess_noise) AS s_aen2
FROM gaiadr3.gaia_source
GROUP BY hpx6
