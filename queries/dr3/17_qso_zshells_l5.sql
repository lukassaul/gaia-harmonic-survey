-- DR3 Gaia-only quasars per QSOC redshift shell, HEALPix level 5, for the matched-circle (topology) search.
-- zbin = FLOOR(4*redshift_qsoc): 0.25-wide shells. DSC quasar label, parallax consistent with zero.
-- Kept by label (joint = purer) and integer G so purity/depth can be chosen later; flags_qsoc = 0 counted separately (cleaner redshifts).
SELECT GAIA_HEALPIX_INDEX(5, g.source_id) AS hpx5, FLOOR(4*q.redshift_qsoc) AS zbin, q.classlabel_dsc_joint AS lab_joint,
  FLOOR(g.phot_g_mean_mag) AS gmag, COUNT(*) AS n, SUM(FLOOR(1.0/(1 + q.flags_qsoc))) AS n_flag0
FROM gaiadr3.qso_candidates AS q
JOIN gaiadr3.gaia_source AS g ON g.source_id = q.source_id
WHERE q.classlabel_dsc = 'quasar' AND q.redshift_qsoc IS NOT NULL AND ABS(g.parallax) < 3*g.parallax_error
GROUP BY hpx5, zbin, lab_joint, gmag
