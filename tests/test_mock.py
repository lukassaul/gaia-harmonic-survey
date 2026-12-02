"""Mock-sky validation of the pipeline. Run: python -m pytest tests  (or python tests/test_mock.py)"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import numpy as np
import gaia_sht as g

NS = 64
TH, PH = g.nest2ang(NS, np.arange(12 * NS * NS))


def test_healpix_geometry():
    assert np.unique(np.round(TH, 12)).size == 4 * NS - 1
    assert np.abs(g.ang2vec(TH, PH).sum(0)).max() < 1e-9


def test_scalar_alm_recovery():
    f = 2 * g.sph_harm_y(3, 2, TH, PH).real + g.sph_harm_y(7, 0, TH, PH).real
    a = g.map2alm(f, TH, PH, 16)
    assert abs(a[3, 2] - 1) < 1e-3 and abs(a[7, 0] - 1) < 1e-3
    a[3, 2] = a[7, 0] = 0
    assert np.abs(a).max() < 1e-3


def _mock_kinematics(seed=0):
    rng = np.random.default_rng(seed)
    gt, gp = g.vec2ang(g.ang2vec(TH, PH) @ g.R_ICRS2GAL.T)
    l, b = gp, np.pi / 2 - gt
    plx = rng.uniform(0.3, 3, l.size)
    p = dict(U=11.1, V=12.2, W=7.3, A=15.3, B=-11.9, C=-3.2, K=-3.3)
    mul = (plx * (p["U"] * np.sin(l) - p["V"] * np.cos(l))
           + (p["A"] * np.cos(2 * l) - p["C"] * np.sin(2 * l) + p["B"]) * np.cos(b)) / g.KAPPA
    mub = (plx * (p["U"] * np.cos(l) * np.sin(b) + p["V"] * np.sin(l) * np.sin(b) - p["W"] * np.cos(b))
           - (p["A"] * np.sin(2 * l) + p["C"] * np.cos(2 * l) + p["K"]) * np.sin(b) * np.cos(b)) / g.KAPPA
    mul += rng.normal(0, 0.5, l.size); mub += rng.normal(0, 0.5, l.size)
    return gt, gp, l, b, plx, mul, mub, p


def test_kinematic_fit():
    _, _, l, b, plx, mul, mub, p = _mock_kinematics()
    r = g.kinematic_fit(l, b, mul, mub, plx)
    for k, v in p.items():
        assert abs(r[k][0] - v) < 5 * r[k][1] + 0.05, (k, r[k], v)


def test_rotation_axis_matches_oort_B():
    gt, gp, *_, mul, mub, p = _mock_kinematics()
    t2, p2, e2, n2 = g.rotate_field(gt, gp, mul, mub, g.R_ICRS2GAL.T)
    om, _ = g.rot_glide_fit(t2, p2, e2, n2)
    om_gal = g.R_ICRS2GAL @ om
    assert abs(om_gal[2] - p["B"] / g.KAPPA) < 0.02 and np.abs(om_gal[:2]).max() < 0.02


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn(); print("ok", name)
