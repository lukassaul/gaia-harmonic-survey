"""Sandbox resolution scan: does the great-circle constellation contrast keep improving at finer pixels / narrower bands?
Levels 5-8 (nside 32-256), widths 0.25-1.5 deg, l_min 16 and 32, raw counts. 100k-star galaxy.
Score = mean z of top-20 pole-space maxima; contrast = periodic (mean of 3 universes) - scrambled control.
Run from repo root: python explore/gc_resolution.py -> results/greatcircle/resolution.*
Score calibrated per resolution: the same top-20 statistic computed on each null (leave-one-out) gives its chance distribution."""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from scipy.special import eval_legendre
exec(open(os.path.join(os.path.dirname(__file__), "greatcircle_sandbox.py")).read().split("MODELS = [")[0])
GP, GM = galaxy(N=100000, seed=7)
from gaia_sht.sht import SHT
import gaia_sht as g

def kernel(lmax, alpha, sig, n=8000):
    tt = np.linspace(0, np.pi, n); s = np.sin(tt); K = np.exp(-0.5 * ((tt - np.deg2rad(alpha)) / np.deg2rad(sig))**2)
    x = np.cos(tt); P0, P1 = np.ones_like(x), x; out = [2 * np.pi * np.trapezoid(K * P0 * s, tt), 2 * np.pi * np.trapezoid(K * P1 * s, tt)]
    for l in range(2, lmax + 1):
        P0, P1 = P1, ((2 * l - 1) * x * P1 - (l - 1) * P0) / l; out.append(2 * np.pi * np.trapezoid(K * P1 * s, tt))
    return np.array(out)

def observe_ns(cps, tree, npix, scramble=None, glim=21.0, dmax=400):
    cnt = np.zeros(npix)
    for Rt, t in cps:
        Dc = np.linalg.norm(t - SUN); Mcut = glim - 5 * np.log10(max(Dc - 70, .01) * 100)
        n = np.searchsorted(GM, Mcut)
        if n == 0: continue
        P = GP[:n]; M = GM[:n]
        if Rt is not None: P = P @ Rt.T
        X = P + t - SUN
        if scramble is not None:
            q = scramble.normal(size=3); q /= np.linalg.norm(q); c = (t - SUN) / Dc
            v = np.cross(c, q); s = np.linalg.norm(v); ang = np.arctan2(s, c @ q)
            if s > 1e-9: X = X @ axrot(v / s, ang).T
        d = np.linalg.norm(X, axis=1); sb = X[:, 2] / d
        A = .7 * .1 / np.maximum(np.abs(sb), .02) * (1 - np.exp(-d * np.maximum(np.abs(sb), .02) / .1))
        ok = (M + 5 * np.log10(d * 100) + A <= glim) & (d <= dmax)
        if ok.any():
            _, pix = tree.query(X[ok] / d[ok, None]); np.add.at(cnt, pix, 1)
    return cnt

MODELS = {"control": (copies("torus", 120), True), "torus aligned": (copies("torus", 120), False),
          "torus tilted": (copies("torus", 120, rotA=30, rotB=20), False), "half-turn": (copies("torus", 120, twist=180), False)}
NN = 16; rows = []
for ns in [32, 64, 128]:
    t0 = time.time(); S = SHT(ns, 2 * ns, np.float32 if ns >= 256 else np.float64)
    th, ph = S.th, S.ph; V = g.ang2vec(th, ph); Vg = V @ g.R_ICRS2GAL.T; tree = cKDTree(Vg)
    _, nb = cKDTree(V).query(V, k=9)
    alms = {}
    for name, (cps, scr) in MODELS.items():
        o = observe_ns(cps, tree, S.npix, np.random.default_rng(99) if scr else None)
        alms[name] = (S.alm(o - o.mean()), [S.alm((lambda c: c - c.mean())(observe_ns(cps, tree, S.npix, np.random.default_rng(4000 + i)))) for i in range(NN)])
    pix_deg = np.sqrt(4 * np.pi / S.npix) * 180 / np.pi
    for sig in [0.25, 0.4, 0.6, 0.9, 1.5]:
        if sig < 0.45 * pix_deg: continue
        Kb = kernel(S.lmax, 90, sig)
        for lmin in [16, 32]:
            K = Kb.copy(); K[:lmin] = 0
            def top20(z):
                ismax = np.all(z[:, None] >= z[nb], axis=1); return float(np.sort(z[ismax])[::-1][:20].mean())
            for name, (a, an) in alms.items():
                h = S.synth(K[:, None] * a); hn = np.array([S.synth(K[:, None] * b) for b in an])
                mu, sd = hn.mean(0), hn.std(0) + 1e-9
                sc = top20((h - mu) / sd)
                loo = []
                for i in range(len(hn)):
                    rest = np.delete(hn, i, 0); loo.append(top20((hn[i] - rest.mean(0)) / (rest.std(0) + 1e-9)))
                rows.append(dict(level=int(np.log2(ns)), pix_deg=round(pix_deg, 2), sigma=sig, lmin=lmin, model=name,
                                 score=sc, null_mean=float(np.mean(loo)), null_sd=float(np.std(loo)), sig=float((sc - np.mean(loo)) / np.std(loo))))
    print(f"level {int(np.log2(ns))} done in {time.time() - t0:.0f}s", flush=True)
R = pd.DataFrame(rows); R.to_csv(f"{OUT}/resolution.csv", index=False)
P = R.pivot_table(index=["level", "sigma", "lmin"], columns="model", values="sig")
P["periodic"] = P[["torus aligned", "torus tilted", "half-turn"]].mean(1); P["contrast"] = P.periodic - P.control
print(P.round(2).to_string())
fig, ax = plt.subplots(figsize=(8, 4.6), dpi=110)
for lmin, ls in [(16, "-"), (32, "--")]:
    for lev, c in zip([5, 6, 7, 8], ["#8ecae6", "#219ebc", "#ffb703", "#fb8500"]):
        try: s = P.xs(lev, level="level").xs(lmin, level="lmin").sort_index()
        except KeyError: continue
        ax.plot(s.index, s.contrast, "o" + ls, color=c, label=f"level {lev}, l_min {lmin}")
ax.set_xscale("log"); ax.set_xlabel("band width σ [deg]"); ax.set_ylabel("calibrated significance: periodic minus control")
ax.set_title("Great-circle detector: resolution and band width (sandbox)"); ax.legend(fontsize=7, ncol=2)
plt.tight_layout(); plt.savefig(f"{OUT}/resolution.png")
