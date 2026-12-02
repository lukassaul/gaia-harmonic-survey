-- Blind all-source map, HEALPix level 6, with parallax shells (RUWE<1.4 for astrometry)
SELECT GAIA_HEALPIX_INDEX(6, source_id) AS hpx6,
  COUNT(*) AS n,
  SUM(CASE WHEN phot_g_mean_mag < 17 THEN 1 ELSE 0 END) AS n_g17,
  SUM(CASE WHEN phot_g_mean_mag BETWEEN 17 AND 19 THEN 1 ELSE 0 END) AS n_g17_19,
  SUM(CASE WHEN phot_g_mean_mag > 19 THEN 1 ELSE 0 END) AS n_g19,
  AVG(phot_g_mean_mag) AS g_mean, AVG(bp_rp) AS bprp_mean,
  AVG(ruwe) AS ruwe_mean, AVG(astrometric_excess_noise) AS excess_noise_mean,
  AVG(astrometric_n_good_obs_al) AS nobs_mean,
  COUNT(CASE WHEN parallax > 1 AND ruwe < 1.4 THEN 1 END)  AS n_near,
  AVG(CASE WHEN parallax > 1 AND ruwe < 1.4 THEN pmra END)     AS pmra_near,
  AVG(CASE WHEN parallax > 1 AND ruwe < 1.4 THEN pmdec END)    AS pmdec_near,
  AVG(CASE WHEN parallax > 1 AND ruwe < 1.4 THEN parallax END) AS plx_near,
  COUNT(CASE WHEN parallax BETWEEN 0.25 AND 1 AND ruwe < 1.4 THEN 1 END)  AS n_mid,
  AVG(CASE WHEN parallax BETWEEN 0.25 AND 1 AND ruwe < 1.4 THEN pmra END)     AS pmra_mid,
  AVG(CASE WHEN parallax BETWEEN 0.25 AND 1 AND ruwe < 1.4 THEN pmdec END)    AS pmdec_mid,
  AVG(CASE WHEN parallax BETWEEN 0.25 AND 1 AND ruwe < 1.4 THEN parallax END) AS plx_mid,
  COUNT(CASE WHEN parallax < 0.25 AND ruwe < 1.4 THEN 1 END)  AS n_far,
  AVG(CASE WHEN parallax < 0.25 AND ruwe < 1.4 THEN pmra END)     AS pmra_far,
  AVG(CASE WHEN parallax < 0.25 AND ruwe < 1.4 THEN pmdec END)    AS pmdec_far,
  AVG(CASE WHEN parallax < 0.25 AND ruwe < 1.4 THEN parallax END) AS plx_far
FROM gaiadr3.gaia_source
GROUP BY hpx6
