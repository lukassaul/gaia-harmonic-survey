-- DR3 qso_candidates (DSC quasar label) binned by astrometric significance, HEALPix level 4.
-- ptier = FLOOR(|plx|/sigma) in 0..2, mtier = FLOOR(PM significance) in 0..4. Significance cuts pass a constant fraction of true
-- zero-motion objects regardless of error size, so tightening them removes stars without re-imprinting the scanning law.
SELECT GAIA_HEALPIX_INDEX(4, g.source_id) AS hpx4, q.classlabel_dsc_joint AS lab_joint, FLOOR(g.phot_g_mean_mag) AS gmag,
  FLOOR(ABS(g.parallax/g.parallax_error)) AS ptier,
  FLOOR(SQRT(POWER(g.pmra/g.pmra_error, 2) + POWER(g.pmdec/g.pmdec_error, 2))) AS mtier,
  COUNT(*) AS n
FROM gaiadr3.qso_candidates AS q
JOIN gaiadr3.gaia_source AS g ON g.source_id = q.source_id
WHERE q.classlabel_dsc = 'quasar' AND g.pmra IS NOT NULL
  AND ABS(g.parallax) < 3*g.parallax_error
  AND POWER(g.pmra/g.pmra_error, 2) + POWER(g.pmdec/g.pmdec_error, 2) < 25
GROUP BY hpx4, lab_joint, gmag, ptier, mtier
