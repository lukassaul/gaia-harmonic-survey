-- DR3 radial-velocity sky: per HEALPix level 5 x distance shell (FLOOR(2*log10(1000/parallax)) = 0.5 dex in distance).
-- Dipole ~ solar motion, quadrupole ~ Galactic rotation; residuals are the survey channel. parallax/error > 5.
SELECT GAIA_HEALPIX_INDEX(5, source_id) AS hpx5, FLOOR(2*LOG10(1000/parallax)) AS dshell, COUNT(*) AS n,
  SUM(radial_velocity) AS s_rv, SUM(radial_velocity*radial_velocity) AS s_rv2,
  SUM(1/(radial_velocity_error*radial_velocity_error)) AS w_rv, SUM(radial_velocity/(radial_velocity_error*radial_velocity_error)) AS wx_rv,
  SUM(pmra) AS s_ra, SUM(pmdec) AS s_de, SUM(bp_rp) AS s_c
FROM gaiadr3.gaia_source
WHERE radial_velocity IS NOT NULL AND parallax > 5*parallax_error
GROUP BY hpx5, dshell
