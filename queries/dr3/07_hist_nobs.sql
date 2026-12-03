-- DR3 per-star histogram of good along-scan observations: counts per value bin x sky region (HEALPix level 1, 48 regions) x FLOOR(G/2).
-- vbin = FLOOR(x / 5); value at bin centre = (vbin + 0.5) * 5. Range restricted to [0, 1500); sources outside are not counted.
SELECT GAIA_HEALPIX_INDEX(1, source_id) AS hpx1,
  FLOOR(phot_g_mean_mag/2) AS gbin,
  FLOOR(astrometric_n_good_obs_al / 5) AS vbin,
  COUNT(*) AS n
FROM gaiadr3.gaia_source
WHERE astrometric_n_good_obs_al >= 0 AND astrometric_n_good_obs_al < 1500
GROUP BY hpx1, gbin, vbin
