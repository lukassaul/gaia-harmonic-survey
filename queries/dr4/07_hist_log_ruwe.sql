-- DR4 per-star histogram of log10 RUWE: counts per value bin x sky region (HEALPix level 1, 48 regions) x FLOOR(G/2).
-- vbin = FLOOR(x / 0.01); value at bin centre = (vbin + 0.5) * 0.01. Range restricted to [-0.3, 2); sources outside are not counted.
SELECT GAIA_HEALPIX_INDEX(1, source_id) AS hpx1,
  FLOOR(phot_g_mean_mag/2) AS gbin,
  FLOOR(LOG10(ruwe) / 0.01) AS vbin,
  COUNT(*) AS n
FROM gaiadr4.gaia_source
WHERE LOG10(ruwe) >= -0.3 AND LOG10(ruwe) < 2
GROUP BY hpx1, gbin, vbin
