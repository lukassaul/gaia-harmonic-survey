"""DR3 pass 3: spectrum-only classes (DSC-Specmod) vs external quasar list. Does the clean-sector S3 survive?
Run from repo root: python explore/pass3.py -> results/pass3/*
"""
import os, sys, json, glob
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import gaia_sht as g
OUT = "results/pass3"; os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(11)
LQ = 10

def fitP(X, labels, e, n, w):
    ww = np.sqrt(np.r_[w, w]); c, *_ = np.linalg.lstsq(X * ww[:, None], np.r_[e, n] * ww, rcond=None)
    P = {}
    for (k, l, m), ci in zip(labels, c): P[(k, l)] = P.get((k, l), 0) + ci**2
    res = np.r_[e, n] - X @ c
    return P, c, float(np.sum(res**2 * np.r_[w, w]) / (2 * len(e) - X.shape[1]))

def analyse(name, th, ph, mra, mde, sig):
    X, labels = g.vsh_design(th, ph, LQ); w = 1 / sig**2
    P, c, chi2 = fitP(X, labels, mra, mde, w); infl = np.sqrt(max(chi2, 1))
    sims = [fitP(X, labels, rng.normal(0, sig * infl), rng.normal(0, sig * infl), w)[0] for _ in range(200)]
    rows = []
    for k in "ST":
        for l in range(1, LQ + 1):
            s = np.array([x[(k, l)] for x in sims])
            sector = "scan" if (k == "S") == (l % 2 == 0) else "clean"
            rows.append(dict(sample=name, kind=k, l=l, sector=sector, ratio=P[(k, l)] / np.median(s), p=float((s >= P[(k, l)]).mean())))
    # glide / rotation in uas/yr
    om, gl = g.rot_glide_fit(th, ph, mra, mde, w)
    return pd.DataFrame(rows), dict(chi2_inflation=round(infl, 3), rotation=om.round(1).tolist(), glide=gl.round(1).tolist(),
                                    glide_amp=round(float(np.linalg.norm(gl)), 2), npix=int(len(th)))

def galmask(th, ph, bmin=20):
    gt, _ = g.vec2ang(g.ang2vec(th, ph) @ g.R_ICRS2GAL.T); return np.abs(90 - np.rad2deg(gt)) > bmin

tables, info = [], {}
# --- external list (level 4), masked the same way for a fair comparison
q = pd.read_csv("data/dr3/04_qso_l4.csv.gz"); th, ph = g.nest2ang(16, q.hpx4.astype(int).values)
mk = galmask(th, ph)
sig = np.sqrt(0.5 * (1 / q.w_ra + 1 / q.w_de)).values * 1e3
t, i = analyse("agn_cross_id |b|>20", th[mk], ph[mk], (q.wx_ra / q.w_ra).values[mk] * 1e3, (q.wx_de / q.w_de).values[mk] * 1e3, sig[mk])
tables.append(t); info["agn_cross_id |b|>20"] = dict(i, n=int(q.n[mk].sum()))

# --- spectrum-only classes from the four sky chunks, aggregated to level 4
c = pd.concat([pd.read_csv(f) for f in sorted(glob.glob("data/dr3/03_class_q*.csv.gz"))])
c = c[c.n_ast > 0]
for cls, flag in [("Specmod quasar", "fq"), ("Specmod galaxy", "fg")]:
    s = c[c[flag] == 1].copy(); s["hpx4"] = (s.hpx5 // 4).astype(int)
    a = s.groupby("hpx4")[["n", "n_ast", "w_ra", "wx_ra", "w_de", "wx_de"]].sum()
    a = a[a.n_ast >= 20]
    th, ph = g.nest2ang(16, a.index.values); mk = galmask(th, ph)
    sig = np.sqrt(0.5 * (1 / a.w_ra + 1 / a.w_de)).values * 1e3
    t, i = analyse(f"{cls} |b|>20", th[mk], ph[mk], (a.wx_ra / a.w_ra).values[mk] * 1e3, (a.wx_de / a.w_de).values[mk] * 1e3, sig[mk])
    tables.append(t); info[f"{cls} |b|>20"] = dict(i, n=int(a.n_ast[mk].sum()))

T = pd.concat(tables); T.to_csv(f"{OUT}/vsh_ratio_by_sample.csv", index=False)
piv = T.pivot_table(index=["sector", "kind", "l"], columns="sample", values="ratio").round(1)
print(piv.to_string()); print(json.dumps(info, indent=1))
json.dump(info, open(f"{OUT}/summary.json", "w"), indent=1)
fig, axs = plt.subplots(1, 2, figsize=(14, 4.5), dpi=120, sharey=True)
for ax, sec in zip(axs, ["clean", "scan"]):
    for smp, d in T[T.sector == sec].groupby("sample"):
        d = d.sort_values(["kind", "l"]); lab = [f"{k}{l}" for k, l in zip(d.kind, d.l)]
        ax.semilogy(lab, d.ratio, "o-", label=smp)
    ax.axhline(1, c="k", lw=.6); ax.set_title(f"{sec} sector: power / noise median"); ax.tick_params(axis="x", rotation=60)
axs[0].legend(fontsize=8); plt.tight_layout(); plt.savefig(f"{OUT}/sector_comparison.png")
