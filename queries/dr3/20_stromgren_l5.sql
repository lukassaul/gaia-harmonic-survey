-- DR3 synthetic Stromgren indices per HEALPix level 5 for F/G stars (0.25 < b-y < 0.50):
-- m1 = (v-b) - (b-y) ~ metallicity, c1 = (u-v) - (v-b) ~ surface gravity / Balmer jump. Binned in b-y (0.05) to control temperature.
SELECT GAIA_HEALPIX_INDEX(5, source_id) AS hpx5, FLOOR(20*(b_stromgren_mag - y_stromgren_mag)) AS bybin, COUNT(*) AS n,
  SUM((v_stromgren_mag - b_stromgren_mag) - (b_stromgren_mag - y_stromgren_mag)) AS s_m1,
  SUM((u_stromgren_mag - v_stromgren_mag) - (v_stromgren_mag - b_stromgren_mag)) AS s_c1
FROM gaiadr3.synthetic_photometry_gspc
WHERE b_stromgren_mag - y_stromgren_mag > 0.25 AND b_stromgren_mag - y_stromgren_mag < 0.50 AND u_stromgren_mag IS NOT NULL
GROUP BY hpx5, bybin
