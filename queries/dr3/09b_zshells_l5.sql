-- Normalised-parallax shells for the noise-regime end of the fly-out video, DR3. HEALPix level 5 x z bin, all stars.
-- zbin = FLOOR(2*parallax/parallax_error) over z in [-6, 6): 0.5-sigma shells, including negative parallaxes.
SELECT GAIA_HEALPIX_INDEX(5, source_id) AS hpx5, FLOOR(2*parallax/parallax_error) AS zbin, COUNT(*) AS n
FROM gaiadr3.gaia_source
WHERE parallax < 6*parallax_error AND parallax >= -6*parallax_error
GROUP BY hpx5, zbin
