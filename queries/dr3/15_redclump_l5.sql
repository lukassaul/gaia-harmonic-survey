-- DR3 reddened red clump: stars within 0.4 mag of the reddening line from the intrinsic clump
-- (BP-RP = 1.2, M_G = 0.5) with slope A_G / E(BP-RP) = 2.0. E(BP-RP) = BP-RP - 1.2 per star -> 3D dust map.
-- HEALPix level 5 x distance shell dshell = FLOOR(5*LOG10(1000/parallax)) (0.2 dex). parallax/error > 5, RUWE < 1.4.
SELECT GAIA_HEALPIX_INDEX(5, source_id) AS hpx5, FLOOR(5*LOG10(1000/parallax)) AS dshell, COUNT(*) AS n,
  SUM(bp_rp - 1.2) AS s_e, SUM((bp_rp - 1.2)*(bp_rp - 1.2)) AS s_e2,
  SUM(phot_g_mean_mag + 5*LOG10(parallax) - 10) AS s_mg
FROM gaiadr3.gaia_source
WHERE parallax > 5*parallax_error AND ruwe < 1.4 AND bp_rp > 1.0 AND bp_rp < 4.5
  AND ABS((phot_g_mean_mag + 5*LOG10(parallax) - 10 - 0.5) - 2.0*(bp_rp - 1.2)) < 0.4
GROUP BY hpx5, dshell
