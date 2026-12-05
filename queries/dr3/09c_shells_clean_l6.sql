-- Distance-shell sky maps for the parallax fly-out video, DR3. HEALPix level 6 x log-parallax bin.
-- Quality-cut version: parallax/error > 5 AND ruwe < 1.4 AND ipd_frac_multi_peak <= 2 (suppresses crowded-field spurious parallaxes). lbin = FLOOR(20*LOG10(parallax [mas])): 0.05 dex shells (~12% in distance).
SELECT GAIA_HEALPIX_INDEX(6, source_id) AS hpx6, FLOOR(20*LOG10(parallax)) AS lbin, COUNT(*) AS n,
  SUM(phot_g_mean_mag) AS s_g, SUM(bp_rp) AS s_c, COUNT(bp_rp) AS n_c
FROM gaiadr3.gaia_source
WHERE parallax > 5*parallax_error AND parallax > 0.1 AND ruwe < 1.4 AND ipd_frac_multi_peak <= 2
GROUP BY hpx6, lbin
