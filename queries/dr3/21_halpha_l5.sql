-- DR3 H-alpha pseudo-equivalent width (ESP-ELS / astrophysical_parameters) per HEALPix level 5, in 0.5-nm EW tiers.
-- Emission lines have negative pseudo-EW; ewbin <= -2 (EW < -1 nm) is a reasonable emitter cut.
SELECT GAIA_HEALPIX_INDEX(5, source_id) AS hpx5, FLOOR(2*ew_espels_halpha) AS ewbin, COUNT(*) AS n
FROM gaiadr3.astrophysical_parameters
WHERE ew_espels_halpha IS NOT NULL AND ew_espels_halpha > -10 AND ew_espels_halpha < 5
GROUP BY hpx5, ewbin
