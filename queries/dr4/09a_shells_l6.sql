-- Distance-shell sky maps for the parallax fly-out video, DR4. HEALPix level 6 x log-parallax bin.
-- Only stars with parallax/error > 5 (real distances). lbin = FLOOR(20*LOG10(parallax [mas])): 0.05 dex shells (~12% in distance).
SELECT GAIA_HEALPIX_INDEX(6, source_id) AS hpx6, FLOOR(20*LOG10(parallax)) AS lbin, COUNT(*) AS n,
  SUM(phot_g_mean_mag) AS s_g, SUM(bp_rp) AS s_c, COUNT(bp_rp) AS n_c
FROM gaiadr4.gaia_source
WHERE parallax > 5*parallax_error AND parallax > 0.1
GROUP BY hpx6, lbin
