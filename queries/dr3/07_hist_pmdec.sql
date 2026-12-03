-- DR3 per-star histogram of pmdec [mas/yr]: counts per value bin x sky region (HEALPix level 1, 48 regions) x FLOOR(G/2).
-- vbin = FLOOR(x / 0.25); value at bin centre = (vbin + 0.5) * 0.25. Range restricted to [-50, 50); sources outside are not counted.
SELECT GAIA_HEALPIX_INDEX(1, source_id) AS hpx1,
  FLOOR(phot_g_mean_mag/2) AS gbin,
  FLOOR(pmdec / 0.25) AS vbin,
  COUNT(*) AS n
FROM gaiadr3.gaia_source
WHERE pmdec >= -50 AND pmdec < 50
GROUP BY hpx1, gbin, vbin
