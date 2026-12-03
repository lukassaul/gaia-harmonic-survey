-- DR3 per-star histogram of G [mag]: counts per value bin x sky region (HEALPix level 1, 48 regions) x FLOOR(G/2).
-- vbin = FLOOR(x / 0.1); value at bin centre = (vbin + 0.5) * 0.1. Range restricted to [2, 22); sources outside are not counted.
SELECT GAIA_HEALPIX_INDEX(1, source_id) AS hpx1,
  FLOOR(phot_g_mean_mag/2) AS gbin,
  FLOOR(phot_g_mean_mag / 0.1) AS vbin,
  COUNT(*) AS n
FROM gaiadr3.gaia_source
WHERE phot_g_mean_mag >= 2 AND phot_g_mean_mag < 22
GROUP BY hpx1, gbin, vbin
