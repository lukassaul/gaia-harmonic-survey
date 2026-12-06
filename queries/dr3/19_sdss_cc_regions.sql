-- DR3 synthetic SDSS photometry (GSPC, from BP/RP spectra): u-g vs g-r per sky region (HEALPix level 0). 0.02 / 0.01 mag bins.
-- VERIFY column names first: SELECT TOP 1 * FROM gaiadr3.synthetic_photometry_gspc
SELECT GAIA_HEALPIX_INDEX(0, source_id) AS hpx0, FLOOR(50*(u_sdss_mag - g_sdss_mag)) AS ugbin,
  FLOOR(100*(g_sdss_mag - r_sdss_mag)) AS grbin, COUNT(*) AS n
FROM gaiadr3.synthetic_photometry_gspc
WHERE u_sdss_mag IS NOT NULL AND g_sdss_mag IS NOT NULL AND r_sdss_mag IS NOT NULL
GROUP BY hpx0, ugbin, grbin
