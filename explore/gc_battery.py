"""Masked, apodized, tapered great-circle detector on every battery map (DR3, level 5): raw and minus 8 shared modes.
Settings: nside 32, lmax 64, sigma 1.0 deg (tuned optimum at level 5), sin^2 multipole ramp l = 16..48.
Mask: the level-6 apodized mask from gc_masked.py averaged to level 5. Nulls: amplitude-adjusted surrogates (phase-randomized, then rank-remapped to the map's own pixel values inside the mask).
Per map: calibrated top-20 significance (leave-one-out over 30 nulls), max z, fraction of z>3 poles in the spin-axis zone.
Run from repo root after battery.py and gc_masked.py: python explore/gc_battery.py -> results/greatcircle/battery_*"""
import os, sys
sys.path.insert(0, os.getcwd())
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
import gaia_sht as g
from gaia_sht.sht import SHT
OUT = "results/greatcircle"
S = SHT(32, 64); V = g.ang2vec(S.th, S.ph); _, NB = cKDTree(V).query(V, k=9)
et, _ = g.vec2ang(V @ g.R_ICRS2ECL.T); EB = 90 - np.rad2deg(et)
W6 = np.load(f"{OUT}/mask_weight_l6.npy"); W = W6.reshape(-1, 4).mean(1)       # nested: children of p are 4p..4p+3
def kernel(lmax, alpha, sig, n=8000):
    tt = np.linspace(0, np.pi, n); s = np.sin(tt); K = np.exp(-0.5 * ((tt - np.deg2rad(alpha)) / np.deg2rad(sig))**2)
    x = np.cos(tt); P0, P1 = np.ones_like(x), x; out = [2 * np.pi * np.trapezoid(K * s, tt), 2 * np.pi * np.trapezoid(K * x * s, tt)]
    for l in range(2, lmax + 1):
        P0, P1 = P1, ((2 * l - 1) * x * P1 - (l - 1) * P0) / l; out.append(2 * np.pi * np.trapezoid(K * P1 * s, tt))
    return np.array(out)
ell = np.arange(65); ramp = np.sin(0.5 * np.pi * np.clip((ell - 16) / 32, 0, 1))**2
K = kernel(64, 90, 1.0) * ramp
def phase_rand(a, rng):
    b = a.copy(); b[:, 1:] = np.abs(a[:, 1:]) * np.exp(2j * np.pi * rng.random(a[:, 1:].shape))
    b[:, 0] = np.abs(a[:, 0]) * rng.choice([-1, 1], a.shape[0]); return b
def aaft(a, f, Wm, rng):
    """Amplitude-adjusted surrogate: phase-randomize, then give the pixels the original values in the same rank order
    (inside the mask), so the one-point distribution is exactly preserved."""
    g_ = S.synth(phase_rand(a, rng)); ins = Wm > 0; out = np.zeros_like(f)
    order = np.argsort(g_[ins]); vals = np.sort(f[ins]); tmp = np.empty(ins.sum()); tmp[order] = vals; out[ins] = tmp
    return out
def top20(z):
    ismax = np.all(z[:, None] >= z[NB], axis=1); return float(np.sort(z[ismax])[::-1][:20].mean())
d = np.load("results/battery/maps_scalar.npz", allow_pickle=True); names = list(d["names"])
rng = np.random.default_rng(8); NN = 30; rows = []
for ver in ["raw", "resid8"]:
    M = d[ver].astype(float)
    for j, nm in enumerate(names):
        f = M[:, j]; ok = np.isfinite(f); Wm = W * ok
        if Wm.sum() < 100: continue
        f = np.where(ok, f, 0.0); f = Wm * (f - np.sum(Wm * f) / Wm.sum())
        a = S.alm(f); h = S.synth(K[:, None] * a)
        hn = np.array([S.synth(K[:, None] * S.alm(aaft(a, f, Wm, rng))) for _ in range(NN)])
        z = (h - hn.mean(0)) / (hn.std(0) + 1e-12)
        loo = [top20((hn[i] - np.delete(hn, i, 0).mean(0)) / (np.delete(hn, i, 0).std(0) + 1e-12)) for i in range(NN)]
        sig = (top20(z) - np.mean(loo)) / np.std(loo); hi = z > 3
        rows.append(dict(map=nm, version=ver, quantity=nm.split("| ")[1], sig=sig, max_z=z.max(),
                         spin_zone_frac=float(np.mean(np.abs(EB[hi]) < 45)) if hi.any() else np.nan, n_hot=int(hi.sum())))
R = pd.DataFrame(rows); R.round(3).to_csv(f"{OUT}/battery_masked_scores_aaft.csv", index=False)
print(f"{len(R)} maps scored")
for ver in ["raw", "resid8"]:
    r = R[R.version == ver]
    print(f"\n[{ver}] calibrated significance: median {r.sig.median():.1f}, maps > 3: {(r.sig > 3).sum()}/{len(r)}, > 5: {(r.sig > 5).sum()}")
    print(r.groupby("quantity").agg(median_sig=("sig", "median"), max_sig=("sig", "max"), spin_zone=("spin_zone_frac", "median")).round(2).sort_values("median_sig", ascending=False).to_string())
print("\nTop 12 (any version):"); print(R.sort_values("sig", ascending=False).head(12)[["map", "version", "sig", "max_z", "spin_zone_frac"]].round(2).to_string(index=False))
fig, axs = plt.subplots(1, 2, figsize=(15, 4.8), dpi=110)
for ax, ver in zip(axs, ["raw", "resid8"]):
    r = R[R.version == ver]; qs = r.groupby("quantity").sig.median().sort_values().index
    for i, q in enumerate(qs):
        v = r[r.quantity == q].sig; ax.scatter(v, np.full(len(v), i) + np.random.default_rng(i).uniform(-.2, .2, len(v)), s=14, alpha=.7)
    ax.set_yticks(range(len(qs))); ax.set_yticklabels(qs, fontsize=8); ax.axvline(0, color="k", lw=.6); ax.axvline(3, color="k", ls=":", lw=.8)
    ax.set_xlabel("calibrated great-circle significance (0 = like random phases)"); ax.set_title(f"All battery maps, masked ({ver})")
plt.tight_layout(); plt.savefig(f"{OUT}/battery_masked_scores_aaft.png")
