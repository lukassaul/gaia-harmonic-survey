-- DR4 blind all-source map, HEALPix level 6 (49,152 px). Density, photometry, scanning-law and jitter templates.
-- Run date: ____  Job ID: ____
SELECT GAIA_HEALPIX_INDEX(6, source_id) AS hpx6,
  COUNT(*) AS n,
  SUM(CASE WHEN phot_g_mean_mag < 13 THEN 1 ELSE 0 END) AS n_g13,
  SUM(CASE WHEN phot_g_mean_mag >= 13 AND phot_g_mean_mag < 17 THEN 1 ELSE 0 END) AS n_g13_17,
  SUM(CASE WHEN phot_g_mean_mag >= 17 AND phot_g_mean_mag < 19 THEN 1 ELSE 0 END) AS n_g17_19,
  SUM(CASE WHEN phot_g_mean_mag >= 19 THEN 1 ELSE 0 END) AS n_g19,
  SUM(phot_g_mean_mag) AS s_g, SUM(phot_g_mean_mag*phot_g_mean_mag) AS s_gg,
  COUNT(bp_rp) AS n_c, SUM(bp_rp) AS s_c, SUM(bp_rp*bp_rp) AS s_cc,
  SUM(astrometric_n_good_obs_al) AS s_nobs,
  SUM(visibility_periods_used) AS s_vis,
  COUNT(ruwe) AS n_ruwe, SUM(ruwe) AS s_ruwe, SUM(ruwe*ruwe) AS s_ruwe2,
  SUM(astrometric_excess_noise) AS s_aen, SUM(astrometric_excess_noise*astrometric_excess_noise) AS s_aen2,
  SUM(CASE WHEN unreliable_astrometry = 1 THEN 1 ELSE 0 END) AS n_unrel_astro
FROM gaiadr4.gaia_source
GROUP BY hpx6
