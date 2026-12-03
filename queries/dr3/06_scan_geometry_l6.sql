-- DR3 scanning-geometry templates, HEALPix level 6: per-pixel means of the scan-direction statistics.
-- Coverage at a point is identical at its antipode, so any instrumental imprint is antipodally even and can be
-- a nonlinear function of these. Used to test whether a map's even-parity structure is explained by coverage.
SELECT GAIA_HEALPIX_INDEX(6, source_id) AS hpx6,
  COUNT(*) AS n,
  SUM(astrometric_n_good_obs_al) AS s_nobs, SUM(visibility_periods_used) AS s_vis,
  SUM(scan_direction_strength_k1) AS s_k1, SUM(scan_direction_strength_k2) AS s_k2,
  SUM(scan_direction_strength_k3) AS s_k3, SUM(scan_direction_strength_k4) AS s_k4,
  SUM(scan_direction_mean_k1) AS s_m1, SUM(scan_direction_mean_k2) AS s_m2,
  SUM(scan_direction_mean_k3) AS s_m3, SUM(scan_direction_mean_k4) AS s_m4,
  SUM(astrometric_matched_transits) AS s_mt, SUM(ipd_frac_multi_peak) AS s_ipdmp
FROM gaiadr3.gaia_source
WHERE phot_g_mean_mag < 19
GROUP BY hpx6
