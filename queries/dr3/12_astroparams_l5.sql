-- DR3 GSP-Phot astrophysical parameters per HEALPix level 5: extinction/reddening (dust template), Teff, logg, [M/H].
-- Split by distance (distance_gspphot < 1 kpc / >= 1 kpc via FLOOR) so near and far dust are separated.
SELECT GAIA_HEALPIX_INDEX(5, source_id) AS hpx5, FLOOR(distance_gspphot/1000) AS dkpc, COUNT(*) AS n,
  SUM(ag_gspphot) AS s_ag, SUM(ag_gspphot*ag_gspphot) AS s_ag2, SUM(ebpminrp_gspphot) AS s_ebr,
  SUM(teff_gspphot) AS s_teff, SUM(logg_gspphot) AS s_logg, SUM(mh_gspphot) AS s_mh, COUNT(mh_gspphot) AS n_mh
FROM gaiadr3.astrophysical_parameters
WHERE ag_gspphot IS NOT NULL AND distance_gspphot < 8000
GROUP BY hpx5, dkpc
