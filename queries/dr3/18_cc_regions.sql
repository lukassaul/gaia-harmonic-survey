-- DR3 native colour-colour diagram (G-RP vs BP-G) per sky region (HEALPix level 0), G < 19. 0.01-mag bins.
-- Also binned by FLOOR(phot_bp_rp_excess_factor*10) to flag blends / emission (excess >~ 1.3 off-locus).
SELECT GAIA_HEALPIX_INDEX(0, source_id) AS hpx0, FLOOR(100*(phot_bp_mean_mag - phot_g_mean_mag)) AS xbin,
  FLOOR(100*(phot_g_mean_mag - phot_rp_mean_mag)) AS ybin, FLOOR(10*phot_bp_rp_excess_factor) AS ebin, COUNT(*) AS n
FROM gaiadr3.gaia_source
WHERE phot_g_mean_mag < 19 AND phot_bp_mean_mag IS NOT NULL AND phot_rp_mean_mag IS NOT NULL
GROUP BY hpx0, xbin, ybin, ebin
