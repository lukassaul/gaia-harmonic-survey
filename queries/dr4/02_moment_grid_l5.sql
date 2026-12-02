-- DR4 moment grid, HEALPix level 5 (12,288 px) x G bin x colour bin x parallax shell.
-- Shell 'x' = no parallax or RUWE >= 1.4 (kept so counts stay complete; excluded from kinematics).
-- Colour split at BP-RP = 1.0 (fixed; see PROTOCOL amendment if changed).
-- Run date: ____  Job ID: ____
SELECT hpx5, gbin, cbin, shell,
  COUNT(*) AS n,
  COUNT(pmra) AS n_ast,
  SUM(parallax) AS s_plx, SUM(parallax*parallax) AS s_plx2,
  SUM(pmra) AS s_ra,  SUM(pmra*pmra) AS s_ra2,  SUM(pmra*pmra*pmra) AS s_ra3,  SUM(pmra*pmra*pmra*pmra) AS s_ra4,
  SUM(pmdec) AS s_de, SUM(pmdec*pmdec) AS s_de2, SUM(pmdec*pmdec*pmdec) AS s_de3, SUM(pmdec*pmdec*pmdec*pmdec) AS s_de4,
  SUM(pmra*pmdec) AS s_rade, SUM(pmra*parallax) AS s_raplx, SUM(pmdec*parallax) AS s_deplx,
  SUM(1/(pmra_error*pmra_error))  AS w_ra, SUM(pmra/(pmra_error*pmra_error))   AS wx_ra,
  SUM(1/(pmdec_error*pmdec_error)) AS w_de, SUM(pmdec/(pmdec_error*pmdec_error)) AS wx_de,
  SUM(phot_g_mean_mag) AS s_g, SUM(bp_rp) AS s_c,
  SUM(ruwe) AS s_ruwe, SUM(astrometric_excess_noise) AS s_aen, SUM(astrometric_excess_noise*astrometric_excess_noise) AS s_aen2,
  SUM(astrometric_n_good_obs_al) AS s_nobs
FROM (
  SELECT GAIA_HEALPIX_INDEX(5, source_id) AS hpx5,
    CASE WHEN phot_g_mean_mag < 13 THEN 'a' WHEN phot_g_mean_mag < 17 THEN 'b'
         WHEN phot_g_mean_mag < 19 THEN 'c' ELSE 'd' END AS gbin,
    CASE WHEN bp_rp IS NULL THEN 'n' WHEN bp_rp < 1.0 THEN 'blue' ELSE 'red' END AS cbin,
    CASE WHEN parallax IS NULL OR ruwe >= 1.4 THEN 'x'
         WHEN parallax > 1 THEN 'near' WHEN parallax >= 0.25 THEN 'mid' ELSE 'far' END AS shell,
    parallax, pmra, pmdec, pmra_error, pmdec_error, phot_g_mean_mag, bp_rp, ruwe,
    astrometric_excess_noise, astrometric_n_good_obs_al
  FROM gaiadr4.gaia_source
) AS t
GROUP BY hpx5, gbin, cbin, shell
