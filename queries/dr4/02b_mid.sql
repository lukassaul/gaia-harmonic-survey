-- DR4 moment grid, shell 'b_mid': HEALPix level 5 x gbin x cbin.
-- gbin = FLOOR(G/2)  (0-based: 6 -> G 12-14, 8 -> G 16-18, ...);  cbin = FLOOR(BP-RP)  (0 -> 0-1 mag, 1 -> 1-2, ...)
-- Shell selection: parallax >= 0.25 AND parallax <= 1
SELECT GAIA_HEALPIX_INDEX(5, source_id) AS hpx5,
  FLOOR(phot_g_mean_mag/2) AS gbin, FLOOR(bp_rp) AS cbin,
  COUNT(*) AS n,
  SUM(parallax) AS s_plx, SUM(parallax*parallax) AS s_plx2,
  SUM(pmra) AS s_ra,  SUM(pmra*pmra) AS s_ra2,  SUM(pmra*pmra*pmra) AS s_ra3,  SUM(pmra*pmra*pmra*pmra) AS s_ra4,
  SUM(pmdec) AS s_de, SUM(pmdec*pmdec) AS s_de2, SUM(pmdec*pmdec*pmdec) AS s_de3, SUM(pmdec*pmdec*pmdec*pmdec) AS s_de4,
  SUM(pmra*pmdec) AS s_rade, SUM(pmra*parallax) AS s_raplx, SUM(pmdec*parallax) AS s_deplx,
  SUM(1/(pmra_error*pmra_error))  AS w_ra, SUM(pmra/(pmra_error*pmra_error))   AS wx_ra,
  SUM(1/(pmdec_error*pmdec_error)) AS w_de, SUM(pmdec/(pmdec_error*pmdec_error)) AS wx_de,
  SUM(phot_g_mean_mag) AS s_g, SUM(bp_rp) AS s_c,
  SUM(ruwe) AS s_ruwe, SUM(astrometric_excess_noise) AS s_aen, SUM(astrometric_excess_noise*astrometric_excess_noise) AS s_aen2,
  SUM(astrometric_n_good_obs_al) AS s_nobs
FROM gaiadr4.gaia_source
WHERE ruwe < 1.4 AND pmra IS NOT NULL AND parallax >= 0.25 AND parallax <= 1
GROUP BY hpx5, gbin, cbin
