-- DR4 per-star histogram of parallax / error: counts per value bin x sky region (HEALPix level 1, 48 regions) x FLOOR(G/2).
-- vbin = FLOOR(x / 0.25); value at bin centre = (vbin + 0.5) * 0.25. Range restricted to [-10, 100); sources outside are not counted.
SELECT GAIA_HEALPIX_INDEX(1, source_id) AS hpx1,
  FLOOR(phot_g_mean_mag/2) AS gbin,
  FLOOR(parallax_over_error / 0.25) AS vbin,
  COUNT(*) AS n
FROM gaiadr4.gaia_source
WHERE parallax_over_error >= -10 AND parallax_over_error < 100
GROUP BY hpx1, gbin, vbin
