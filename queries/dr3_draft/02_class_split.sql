-- Class-split map (BP/RP-spectrum-only DSC-Specmod classes), HEALPix level 6
SELECT hpx6, cls,
  COUNT(*) AS n,
  AVG(phot_g_mean_mag) AS g_mean, AVG(bp_rp) AS bprp_mean,
  COUNT(pmra) AS n_ast,
  AVG(parallax) AS plx_mean, AVG(pmra) AS pmra_mean, AVG(pmdec) AS pmdec_mean,
  SUM(pmra/(pmra_error*pmra_error)) / SUM(1/(pmra_error*pmra_error))     AS pmra_w,
  SUM(pmdec/(pmdec_error*pmdec_error)) / SUM(1/(pmdec_error*pmdec_error)) AS pmdec_w,
  SQRT(1/SUM(1/(pmra_error*pmra_error)))  AS pmra_err,
  SQRT(1/SUM(1/(pmdec_error*pmdec_error))) AS pmdec_err
FROM (
  SELECT GAIA_HEALPIX_INDEX(6, source_id) AS hpx6,
         CASE WHEN classprob_dsc_specmod_quasar > 0.5 THEN 'qso'
              WHEN classprob_dsc_specmod_galaxy > 0.5 THEN 'gal'
              WHEN classprob_dsc_specmod_star   > 0.5 THEN 'star'
              ELSE 'none' END AS cls,
         phot_g_mean_mag, bp_rp, parallax, pmra, pmdec, pmra_error, pmdec_error
  FROM gaiadr3.gaia_source
  WHERE ruwe < 1.4 OR ruwe IS NULL
) AS t
GROUP BY hpx6, cls
