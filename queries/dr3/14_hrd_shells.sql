-- DR3 HR diagram per distance shell, for the HRD fly-out video.
-- lbin = FLOOR(10*LOG10(parallax [mas])): 0.1 dex shells. cbin = FLOOR(33*bp_rp) (~0.03 mag), mbin = FLOOR(6.67*M_G) (0.15 mag),
-- M_G = G + 5 log10(parallax) - 10 (no extinction correction). btier = FLOOR(ABS(b)/20): 0 plane (|b|<20), 1 mid, 2+ high latitude.
-- parallax/error > 5, RUWE < 1.4.
SELECT FLOOR(10*LOG10(parallax)) AS lbin, FLOOR(ABS(b)/20) AS btier, FLOOR(33*bp_rp) AS cbin,
  FLOOR(6.67*(phot_g_mean_mag + 5*LOG10(parallax) - 10)) AS mbin, COUNT(*) AS n
FROM gaiadr3.gaia_source
WHERE parallax > 5*parallax_error AND parallax > 0.1 AND ruwe < 1.4 AND bp_rp IS NOT NULL
GROUP BY lbin, btier, cbin, mbin
