-- DR3 Gaia-only quasar sample via qso_candidates (6.6M rows, light join), HEALPix level 4.
-- Uses only the DSC classifier labels (BP/RP spectra + photometry; no external catalogue, no proper motions):
-- classlabel_dsc = 'quasar' (Specmod/Allosmod/Combmod) and classlabel_dsc_joint = 'quasar' (purer, both agree).
-- Parallax consistent with zero to remove nearby stars. Grouped by both labels and integer G.
SELECT GAIA_HEALPIX_INDEX(4, g.source_id) AS hpx4,
  q.classlabel_dsc AS lab, q.classlabel_dsc_joint AS lab_joint,
  FLOOR(g.phot_g_mean_mag) AS gmag, COUNT(*) AS n
FROM gaiadr3.qso_candidates AS q
JOIN gaiadr3.gaia_source AS g ON g.source_id = q.source_id
WHERE q.classlabel_dsc = 'quasar'
  AND ABS(g.parallax) < 3*g.parallax_error
GROUP BY hpx4, lab, lab_joint, gmag
