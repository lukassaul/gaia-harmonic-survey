-- Colour-sweep video, DR4: HEALPix level 5 x BP-RP slice. cbin = FLOOR(20*bp_rp): 0.05 mag slices over [-0.6, 5).
-- Mean parallax (for distance tinting) and mean G per cell.
SELECT GAIA_HEALPIX_INDEX(5, source_id) AS hpx5, FLOOR(20*bp_rp) AS cbin, COUNT(*) AS n,
  SUM(parallax) AS s_plx, COUNT(parallax) AS n_plx, SUM(phot_g_mean_mag) AS s_g
FROM gaiadr4.gaia_source
WHERE bp_rp >= -0.6 AND bp_rp < 5
GROUP BY hpx5, cbin
