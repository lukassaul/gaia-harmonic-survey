-- DR4 minus DR3 proper motion for the DR3 external quasars (agn_cross_id), HEALPix level 3.
-- Quasars should not move: the mean dmu field is the DR3->DR4 frame spin/glide difference plus any real signal.
-- VERIFY gaiadr4.dr3_neighbourhood columns as in 08_dpm_q*.
SELECT GAIA_HEALPIX_INDEX(3, a.source_id) AS hpx3, COUNT(*) AS n,
  SUM(b.pmra-a.pmra) AS s_dx, SUM(b.pmdec-a.pmdec) AS s_dy,
  SUM((b.pmra-a.pmra)*(b.pmra-a.pmra)) AS s_dx2, SUM((b.pmdec-a.pmdec)*(b.pmdec-a.pmdec)) AS s_dy2,
  SUM(1/(a.pmra_error*a.pmra_error)) AS w3x, SUM(1/(a.pmdec_error*a.pmdec_error)) AS w3y,
  SUM((b.pmra-a.pmra)/(a.pmra_error*a.pmra_error)) AS wdx, SUM((b.pmdec-a.pmdec)/(a.pmdec_error*a.pmdec_error)) AS wdy,
  SUM(b.parallax-a.parallax) AS s_dp, SUM((b.parallax-a.parallax)*(b.parallax-a.parallax)) AS s_dp2,
  SUM(b.parallax) AS s_p4, SUM(a.parallax) AS s_p3,
  SUM(a.phot_g_mean_mag) AS s_g
FROM gaiadr3.agn_cross_id AS q
JOIN gaiadr4.dr3_neighbourhood AS x ON x.dr3_source_id = q.source_id
JOIN gaiadr3.gaia_source AS a ON a.source_id = q.source_id
JOIN gaiadr4.gaia_source AS b ON b.source_id = x.dr4_source_id
WHERE a.pmra IS NOT NULL AND b.pmra IS NOT NULL AND x.angular_distance < 100
GROUP BY hpx3
