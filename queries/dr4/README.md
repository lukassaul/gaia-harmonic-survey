# DR4 queries

Submit each as an **async** job at https://gea.esac.esa.int/archive/ (logged in). The archive allows 5 jobs running at once.
Download results as CSV into `data/dr4/` using the same file stem (e.g. `01_map_l6.csv`), and fill in the run date and job ID at the top of each `.sql`.

| File | Grid | Expected rows | Purpose |
|---|---|---|---|
| 01_map_l6.sql | level 6 | ~49k | Density by magnitude, colour, scanning-law and jitter templates |
| 02_moment_grid_l5.sql | level 5 × G × colour × shell | ≲ 400k | Moments for all derived kinematic maps |
| 03_class_grid_l5.sql | level 5 × class × G | ≲ 100k | Spectrum-only class split (joins ap_class) |
| 04_crf4_qso_l4.sql | level 4 | ~3k | Reference-frame quasars |

Columns were checked against the published DR4 gaia_source data model (2 Dec 2026). The `ap_class` and `gaia_crf4` column names are **unverified**; check them before running 03 and 04.
If a job times out, add `WHERE source_id < 2305843009213693952` and `>=` (two halves of the sky) and run both. The sums merge exactly.
