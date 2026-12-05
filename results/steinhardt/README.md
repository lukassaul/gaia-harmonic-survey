# Status: FAILED VALIDATION — do not interpret

`explore/steinhardt.py` (Q_l of the 24 strongest great-circle poles, vs scrambled / phase-randomized nulls) does not
separate periodic sandbox universes from the scrambled control (3-torus z ≈ -1.2, control z ≈ +1.2; see
`sandbox_order.csv`). The Gaia-map ranking in `battery_order.csv` therefore reflects large-scale anisotropy
(clustered peaks from the Galactic plane and scanning pattern), not lattice order.

Suspected causes: Q_l of a small peak set is dominated by clustering; the off-centre view gives an uneven mix of
lattice-direction families; Steinhardt's method proper uses bond vectors between neighbouring points, not positions.
Next version: neighbour-bond Q_l, clustering-insensitive normalisation, cubic / hexagonal / icosahedral references,
re-validated on the sandbox before any Gaia map is scored.
