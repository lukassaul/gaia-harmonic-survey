-- External-catalogue quasars (agn_cross_id), HEALPix level 4, inverse-variance weighted
-- NB: selection used astrometric criteria; do not treat as an unbiased sample of quasar motion.
SELECT GAIA_HEALPIX_INDEX(4, g.source_id) AS hpx4, COUNT(*) AS n,
  SUM(g.pmra / (g.pmra_error*g.pmra_error)) / SUM(1/(g.pmra_error*g.pmra_error))     AS pmra_w,
  SUM(g.pmdec / (g.pmdec_error*g.pmdec_error)) / SUM(1/(g.pmdec_error*g.pmdec_error)) AS pmdec_w,
  SQRT(1/SUM(1/(g.pmra_error*g.pmra_error)))  AS pmra_err,
  SQRT(1/SUM(1/(g.pmdec_error*g.pmdec_error))) AS pmdec_err
FROM gaiadr3.agn_cross_id AS a
JOIN gaiadr3.gaia_source AS g USING (source_id)
WHERE g.pmra IS NOT NULL
GROUP BY hpx4
