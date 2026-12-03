-- DR3 per-star histogram of astrometric excess noise [mas]: counts per value bin x sky region (HEALPix level 1, 48 regions) x FLOOR(G/2).
-- vbin = FLOOR(x / 0.05); value at bin centre = (vbin + 0.5) * 0.05. Range restricted to [0, 10); sources outside are not counted.
SELECT GAIA_HEALPIX_INDEX(1, source_id) AS hpx1,
  FLOOR(phot_g_mean_mag/2) AS gbin,
  FLOOR(astrometric_excess_noise / 0.05) AS vbin,
  COUNT(*) AS n
FROM gaiadr3.gaia_source
WHERE astrometric_excess_noise >= 0 AND astrometric_excess_noise < 10
GROUP BY hpx1, gbin, vbin
