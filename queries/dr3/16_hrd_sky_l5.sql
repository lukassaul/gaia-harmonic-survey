-- DR3 sky maps of every coarse HR-diagram box, for pole-space analysis of stellar populations. HEALPix level 5.
-- cbin = FLOOR(4*bp_rp) (0.25 mag), mbin = FLOOR(M_G) (1 mag), M_G = G + 5 log10(parallax) - 10 (no extinction correction).
-- Segments (young upper MS, red clump, giants, BHB, WD, M dwarfs, ...) are assembled from boxes offline. parallax/error > 5, RUWE < 1.4.
SELECT GAIA_HEALPIX_INDEX(5, source_id) AS hpx5, FLOOR(4*bp_rp) AS cbin,
  FLOOR(phot_g_mean_mag + 5*LOG10(parallax) - 10) AS mbin, COUNT(*) AS n
FROM gaiadr3.gaia_source
WHERE parallax > 5*parallax_error AND ruwe < 1.4 AND bp_rp IS NOT NULL
GROUP BY hpx5, cbin, mbin
