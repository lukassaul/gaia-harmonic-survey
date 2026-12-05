-- DR4 minus DR3 proper motion, star by star, chunk 5/5 (DR3 source_id range). HEALPix level 4 x integer G x z-tier.
-- z-tier = FLOOR(log10(1 + |dmu|^2 / sigma3^2)) separates consistent stars (0) from accelerating ones (binaries, >=1).
-- NB: DR4 contains the DR3 data, so errors are correlated: expect Var(dmu) ~ sigma3^2 - sigma4^2 for single stars.
-- Parallax difference: zero for every real star, so its mean is the DR3->DR4 zero-point change (mag/colour/position).
-- VERIFY table/columns: gaiadr4.dr3_neighbourhood (dr3_source_id, dr4_source_id, angular_distance [mas], magnitude_difference).
SELECT GAIA_HEALPIX_INDEX(4, a.source_id) AS hpx4, FLOOR(b.phot_g_mean_mag) AS gmag,
  FLOOR(LOG10(1 + ((b.pmra-a.pmra)*(b.pmra-a.pmra) + (b.pmdec-a.pmdec)*(b.pmdec-a.pmdec))
                 / (a.pmra_error*a.pmra_error + a.pmdec_error*a.pmdec_error))) AS ztier,
  COUNT(*) AS n,
  SUM(b.pmra-a.pmra) AS s_dx, SUM(b.pmdec-a.pmdec) AS s_dy,
  SUM((b.pmra-a.pmra)*(b.pmra-a.pmra)) AS s_dx2, SUM((b.pmdec-a.pmdec)*(b.pmdec-a.pmdec)) AS s_dy2,
  SUM((b.pmra-a.pmra)*(b.pmdec-a.pmdec)) AS s_dxdy,
  SUM(a.pmra_error*a.pmra_error) AS s_v3x, SUM(a.pmdec_error*a.pmdec_error) AS s_v3y,
  SUM(b.pmra_error*b.pmra_error) AS s_v4x, SUM(b.pmdec_error*b.pmdec_error) AS s_v4y,
  SUM(b.parallax-a.parallax) AS s_dp, SUM((b.parallax-a.parallax)*(b.parallax-a.parallax)) AS s_dp2,
  SUM(a.parallax_error*a.parallax_error) AS s_vp3, SUM(b.parallax_error*b.parallax_error) AS s_vp4,
  SUM(b.nu_eff_used_in_astrometry) AS s_nu, SUM(b.bp_rp) AS s_c,
  SUM(a.parallax) AS s_plx, SUM(a.ruwe) AS s_ruwe3, SUM(b.ruwe) AS s_ruwe4
FROM gaiadr4.dr3_neighbourhood AS x
JOIN gaiadr3.gaia_source AS a ON a.source_id = x.dr3_source_id
JOIN gaiadr4.gaia_source AS b ON b.source_id = x.dr4_source_id
WHERE a.pmra IS NOT NULL AND b.pmra IS NOT NULL
  AND x.angular_distance < 100 AND ABS(x.magnitude_difference) < 0.5
  AND a.source_id >= 6917529027641081856 AND a.source_id < 9223372036854775807
GROUP BY hpx4, gmag, ztier
