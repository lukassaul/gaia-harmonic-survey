-- DR3 per-star histogram of BP-RP [mag]: counts per value bin x sky region (HEALPix level 1, 48 regions) x FLOOR(G/2).
-- vbin = FLOOR(x / 0.05); value at bin centre = (vbin + 0.5) * 0.05. Range restricted to [-1, 6); sources outside are not counted.
SELECT GAIA_HEALPIX_INDEX(1, source_id) AS hpx1,
  FLOOR(phot_g_mean_mag/2) AS gbin,
  FLOOR(bp_rp / 0.05) AS vbin,
  COUNT(*) AS n
FROM gaiadr3.gaia_source
WHERE bp_rp >= -1 AND bp_rp < 6
GROUP BY hpx1, gbin, vbin
