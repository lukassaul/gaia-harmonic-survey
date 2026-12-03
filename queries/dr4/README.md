# DR4 queries

Submit each as an **async** job at https://gea.esac.esa.int/archive/ (logged in). The archive allows 5 jobs running at once.
Fetch with `scripts/fetch.sh queries/dr4/<file>.sql`; job URLs are logged in `data/jobs.log`. Results in `data/dr4/` stay sealed until the DR3 predictions are committed.

| File | Grid | Purpose |
|---|---|---|
| 01_map_l6.sql | level 6 | Totals: density, colour, scanning-law and jitter templates |
| 02a_near / 02b_mid / 02c_far | level 5 x FLOOR(G/2) x FLOOR(BP-RP) | Moments per parallax shell (RUWE < 1.4) |
| 03_class_grid_l5.sql | level 5 x class flags x bright/faint | Spectrum-only class split (joins ap_class) |
| 04_crf4_qso_l4.sql | level 4 | Reference-frame quasars |

The archive's ADQL parser does **not** support `CASE`; binning uses `FLOOR()` and shells are separate `WHERE` queries.
Columns were checked against the published DR4 gaia_source data model (2 Dec 2026). The `ap_class` and `gaia_crf4` column names are **unverified**; check them before running 03 and 04.
If a job times out, add `WHERE source_id < 3458764513820540928` and `>=` (two halves of the sky) and run both. The sums merge exactly.
