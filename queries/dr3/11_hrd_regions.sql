-- DR3 Hertzsprung-Russell diagram per sky region (HEALPix level 0, 12 regions).
-- M_G = G + 5 log10(parallax [mas]) - 10. Bins: 0.02 mag in BP-RP, 0.1 mag in M_G. parallax/error > 10, RUWE < 1.4.
SELECT GAIA_HEALPIX_INDEX(0, source_id) AS hpx0, FLOOR(50*bp_rp) AS cbin,
  FLOOR(10*(phot_g_mean_mag + 5*LOG10(parallax) - 10)) AS mbin, COUNT(*) AS n
FROM gaiadr3.gaia_source
WHERE parallax > 10*parallax_error AND ruwe < 1.4 AND bp_rp IS NOT NULL
GROUP BY hpx0, cbin, mbin
