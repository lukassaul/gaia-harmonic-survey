-- DR4 reference-frame quasars (gaia_crf4), HEALPix level 4 (3,072 px). Moments + inverse-variance sums.
-- NB: CRF selection used astrometric criteria; compare with the spectrum-only 'qso' class from 03.
-- VERIFY in the archive: gaiadr4.gaia_crf4 has a source_id column joinable to gaia_source.
-- Run date: ____  Job ID: ____
SELECT GAIA_HEALPIX_INDEX(4, g.source_id) AS hpx4,
  COUNT(*) AS n, COUNT(g.pmra) AS n_ast,
  SUM(g.pmra) AS s_ra, SUM(g.pmra*g.pmra) AS s_ra2, SUM(g.pmdec) AS s_de, SUM(g.pmdec*g.pmdec) AS s_de2,
  SUM(g.pmra*g.pmdec) AS s_rade,
  SUM(1/(g.pmra_error*g.pmra_error))  AS w_ra, SUM(g.pmra/(g.pmra_error*g.pmra_error))   AS wx_ra,
  SUM(1/(g.pmdec_error*g.pmdec_error)) AS w_de, SUM(g.pmdec/(g.pmdec_error*g.pmdec_error)) AS wx_de,
  SUM(g.parallax) AS s_plx, SUM(g.phot_g_mean_mag) AS s_g, SUM(g.bp_rp) AS s_c
FROM gaiadr4.gaia_crf4 AS q
JOIN gaiadr4.gaia_source AS g ON g.source_id = q.source_id
GROUP BY hpx4
