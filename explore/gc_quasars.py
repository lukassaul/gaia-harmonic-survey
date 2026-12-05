"""Pole-space (great-circle) analysis of DR3 quasar count maps.
 A) agn_cross_id quasars, level 4 (nside 16, lmax 32): sigma 2.5 deg, multipole ramp 8..24
 B) DSC-Specmod quasar candidates (P>0.5), level 5 (nside 32, lmax 64): sigma 1.0 deg, ramp 16..48
Mask: level-6 apodized mask averaged down. Surrogates: amplitude-adjusted (AAFT). Scored raw and after removing the
Galactic-latitude profile. Run from repo root: python explore/gc_quasars.py -> results/greatcircle/quasars.*"""
import os, sys, glob
sys.path.insert(0, os.getcwd())
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
import gaia_sht as g
from gaia_sht.sht import SHT
OUT = "results/greatcircle"; W6 = np.load(f"{OUT}/mask_weight_l6.npy")
def kernel(lmax, alpha, sig, n=8000):
    tt = np.linspace(0, np.pi, n); s = np.sin(tt); K = np.exp(-0.5 * ((tt - np.deg2rad(alpha)) / np.deg2rad(sig))**2)
    x = np.cos(tt); P0, P1 = np.ones_like(x), x; out = [2 * np.pi * np.trapezoid(K * s, tt), 2 * np.pi * np.trapezoid(K * x * s, tt)]
    for l in range(2, lmax + 1):
        P0, P1 = P1, ((2 * l - 1) * x * P1 - (l - 1) * P0) / l; out.append(2 * np.pi * np.trapezoid(K * P1 * s, tt))
    return np.array(out)
def setup(ns, sig, l0, l1):
    S = SHT(ns, 2 * ns); V = g.ang2vec(S.th, S.ph); _, NB = cKDTree(V).query(V, k=9)
    ell = np.arange(S.lmax + 1); K = kernel(S.lmax, 90, sig) * np.sin(0.5 * np.pi * np.clip((ell - l0) / (l1 - l0), 0, 1))**2
    W = W6.reshape(-1, 4**(6 - int(np.log2(ns)))).mean(1)
    Vg = V @ g.R_ICRS2GAL.T; gt, gp = g.vec2ang(Vg); GL, GB = np.rad2deg(gp), 90 - np.rad2deg(gt)
    return S, NB, K, W, GL, GB
def phase_rand(a, rng):
    b = a.copy(); b[:, 1:] = np.abs(a[:, 1:]) * np.exp(2j * np.pi * rng.random(a[:, 1:].shape))
    b[:, 0] = np.abs(a[:, 0]) * rng.choice([-1, 1], a.shape[0]); return b
def score(f0, S, NB, K, W, rng, NN=40):
    ok = np.isfinite(f0); Wm = W * ok; f = np.where(ok, f0, 0.0); f = Wm * (f - np.sum(Wm * f) / Wm.sum())
    a = S.alm(f); h = S.synth(K[:, None] * a); ins = Wm > 0
    def aaft():
        g_ = S.synth(phase_rand(a, rng)); out = np.zeros_like(f); o = np.argsort(g_[ins]); tmp = np.empty(ins.sum()); tmp[o] = np.sort(f[ins]); out[ins] = tmp; return out
    hn = np.array([S.synth(K[:, None] * S.alm(aaft())) for _ in range(NN)])
    def top20(z):
        im = np.all(z[:, None] >= z[NB], axis=1); return float(np.sort(z[im])[::-1][:20].mean())
    z = (h - hn.mean(0)) / (hn.std(0) + 1e-12)
    loo = [top20((hn[i] - np.delete(hn, i, 0).mean(0)) / (np.delete(hn, i, 0).std(0) + 1e-12)) for i in range(NN)]
    return (top20(z) - np.mean(loo)) / np.std(loo), z
def delat(f0, W, GB):
    bb = np.floor(GB).astype(int); ok = np.isfinite(f0) & (W > 0); prof = pd.Series(f0[ok]).groupby(bb[ok]).median()
    return f0 - prof.reindex(bb).values
rng = np.random.default_rng(31); rows = []; figs = []
# A) agn_cross_id
S, NB, K, W, GL, GB = setup(16, 2.5, 8, 24)
q = pd.read_csv("data/dr3/04_qso_l4.csv.gz"); A = np.full(S.npix, np.nan); A[q.hpx4.astype(int).values] = q.n.values
# B) Specmod quasar candidates
c = pd.concat([pd.read_csv(f) for f in sorted(glob.glob("data/dr3/03_class_q*.csv.gz"))]); c = c[c.fq == 1]
S5, NB5, K5, W5, GL5, GB5 = setup(32, 1.0, 16, 48)
Bm = np.full(S5.npix, np.nan); cc = c.groupby(c.hpx5.astype(int)).n.sum(); Bm[cc.index.values] = cc.values
cf = c[c.ffaint == 1].groupby(c[c.ffaint == 1].hpx5.astype(int)).n.sum(); Bf = np.full(S5.npix, np.nan); Bf[cf.index.values] = cf.values
for name, f0, (SS, nb, KK, WW, gl, gb) in [("agn_cross_id quasars (1.6M, level 4)", A, (S, NB, K, W, GL, GB)),
                                           ("Specmod quasar candidates, all (level 5)", Bm, (S5, NB5, K5, W5, GL5, GB5)),
                                           ("Specmod quasar candidates, G>19 (level 5)", Bf, (S5, NB5, K5, W5, GL5, GB5))]:
    s_raw, z_raw = score(f0, SS, nb, KK, WW, rng); s_lat, z_lat = score(delat(f0, WW, gb), SS, nb, KK, WW, rng)
    hi = z_raw > 3; frac = float(np.mean(np.abs(gb[hi]) > 60)) if hi.any() else np.nan
    im = np.all(z_lat[:, None] >= z_lat[nb], axis=1); pk = np.where(im & (gb >= 0))[0]; pk = pk[np.argsort(-z_lat[pk])][:5]
    rows.append(dict(sample=name, n_objects=int(np.nansum(f0)), score_raw=round(s_raw, 1), plane_aligned_frac=round(frac, 2),
                     score_latitude_removed=round(s_lat, 1), top_poles_after=", ".join(f"({gl[k]:.0f},{gb[k]:.0f}) z={z_lat[k]:.1f}" for k in pk)))
    figs.append((name, f0, z_lat, SS)); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(f"{OUT}/quasars.csv", index=False)
fig, axs = plt.subplots(len(figs), 2, figsize=(14, 3.6 * len(figs)), dpi=95); fig.patch.set_facecolor("#07090f")
for r, (name, f0, z, SS) in enumerate(figs):
    V = g.ang2vec(SS.th, SS.ph) @ g.R_ICRS2GAL.T; tree = cKDTree(V)
    nx, ny = 640, 320; x = np.linspace(-2 * np.sqrt(2), 2 * np.sqrt(2), nx); y = np.linspace(-np.sqrt(2), np.sqrt(2), ny)
    X_, Y_ = np.meshgrid(x, y); ins = X_**2 / 8 + Y_**2 / 2 <= 1; t_ = np.arcsin(np.clip(Y_ / np.sqrt(2), -1, 1))
    lat = np.arcsin(np.clip((2 * t_ + np.sin(2 * t_)) / np.pi, -1, 1)); lon = -np.pi * X_ / (2 * np.sqrt(2) * np.cos(t_) + 1e-12)
    _, mi = tree.query(g.ang2vec(np.pi / 2 - lat, lon).reshape(-1, 3)); mi = mi.reshape(ny, nx)
    for c_, (v, t, cm) in enumerate([(np.log10(np.where(f0 > 0, f0, np.nan)), f"{name}: counts", "magma"), (z, "pole space (latitude profile removed)", "RdBu_r")]):
        a_ = np.asarray(v, float)[mi]; a_[~ins] = np.nan; ax = axs[r, c_]
        if cm == "magma": ax.imshow(a_, origin="lower", cmap=cm, vmin=np.nanpercentile(a_, 2), vmax=np.nanpercentile(a_, 98))
        else: ax.imshow(a_, origin="lower", cmap=cm, vmin=-6, vmax=6)
        ax.set_title(t, color="w", fontsize=10); ax.axis("off")
plt.tight_layout(); plt.savefig(f"{OUT}/quasars.png", facecolor=fig.get_facecolor())

# ---------------- diagnose the Specmod candidates' residual poles
print("\nDiagnosis of Specmod candidate poles:")
V5 = g.ang2vec(S5.th, S5.ph); Vg5 = V5 @ g.R_ICRS2GAL.T
et, _ = g.vec2ang(V5 @ g.R_ICRS2ECL.T); EB5 = 90 - np.rad2deg(et)
def lb2v(l, b): return g.ang2vec(np.deg2rad(90 - b), np.deg2rad(l))
for (l, b) in [(357, 70), (310, 54), (63, 58)]:
    p = lb2v(l, b); k = np.argmax(Vg5 @ p)
    dl = np.rad2deg(np.arccos(abs(lb2v(280.5, -32.9) @ p))); ds = np.rad2deg(np.arccos(abs(lb2v(302.8, -44.3) @ p)))
    print(f"  pole ({l},{b}): ecliptic lat {EB5[k]:.0f}; its great circle passes {abs(90-dl):.0f} deg from the LMC, {abs(90-ds):.0f} deg from the SMC")
# extended Magellanic mask (25 deg LMC, 15 deg SMC) and scan templates
s6 = pd.read_csv("data/dr3/06_scan_geometry_l6.csv.gz"); s6["hp"] = (s6.hpx6 // 4).astype(int); a6 = s6.groupby("hp").sum(numeric_only=True)
def full(x): o = np.full(S5.npix, np.nan); o[x.index.values] = x.values; return o
cols = []
for k in ["nobs", "vis", "k1", "k2", "k3", "k4", "mt"]:
    t = full(a6[f"s_{k}"] / a6.n); t = (t - np.nanmean(t)) / np.nanstd(t); cols += [t, t**2]
for i, k in enumerate(["m1", "m2", "m3", "m4"], 1):
    ang = np.deg2rad(full(a6[f"s_{k}"] / a6.n)); cols += [np.sin(i * ang), np.cos(i * ang)]
TT = np.c_[np.ones(S5.npix), np.array(cols).T]
def detemplate(f0):
    ok = np.isfinite(f0) & np.all(np.isfinite(TT), 1) & (W5 > 0); cf, *_ = np.linalg.lstsq(TT[ok], f0[ok], rcond=None)
    r = np.full_like(f0, np.nan); r[ok] = f0[ok] - TT[ok] @ cf; return r
ext = (Vg5 @ lb2v(280.5, -32.9) > np.cos(np.deg2rad(25))) | (Vg5 @ lb2v(302.8, -44.3) > np.cos(np.deg2rad(15)))
W5e = W5 * ~ext
base = delat(Bm, W5, GB5)
for lab, f0, WW in [("latitude removed (as above)", base, W5), ("+ scan templates removed", detemplate(base), W5),
                    ("+ Magellanic mask widened to 25/15 deg", base, W5e), ("+ both", detemplate(base), W5e)]:
    s_, _ = score(f0, S5, NB5, K5, WW, rng); print(f"  {lab:40s} score {s_:5.1f}")
