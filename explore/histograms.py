"""One-point statistics for every battery map: histogram of pixel values, raw and minus 8 shared modes.
Per map: robust skew/kurtosis, fraction of pixels beyond 5 robust sigma, and the most extreme pixels (l, b)
so tail features can be identified later.  Run after battery.py:  python explore/histograms.py
Outputs: results/histograms/<quantity>.png, tails.csv, onepoint_stats.csv
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import gaia_sht as g
from scipy.stats import skew, kurtosis
exec(open(os.path.join(os.path.dirname(__file__), "_sht32.py")).read())
OUT = "results/histograms"; os.makedirs(OUT, exist_ok=True)
d = np.load("results/battery/maps_scalar.npz", allow_pickle=True); names = list(d["names"])
GT, GP = g.vec2ang(g.ang2vec(TH, PH) @ g.R_ICRS2GAL.T); L = np.rad2deg(GP); B = 90 - np.rad2deg(GT)

def rz(x):
    m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)); return (x - m) / (s if s > 0 else 1)

stats, tails = [], []
for ver in ["raw", "resid8"]:
    M = d[ver].astype(float)
    for j, nm in enumerate(names):
        z = rz(M[:, j]); ok = np.isfinite(z); zz = z[ok]
        stats.append(dict(map=nm, version=ver, skew=skew(zz), kurt=kurtosis(zz),
                          frac_gt5=np.mean(np.abs(zz) > 5), n_gt5=int(np.sum(np.abs(zz) > 5))))
        if ver == "resid8":
            top = np.argsort(-np.abs(np.where(ok, z, 0)))[:5]
            for t in top:
                tails.append(dict(map=nm, z=round(z[t], 1), l=round(L[t], 1), b=round(B[t], 1)))
S = pd.DataFrame(stats); S.round(4).to_csv(f"{OUT}/onepoint_stats.csv", index=False)
pd.DataFrame(tails).to_csv(f"{OUT}/tails.csv", index=False)

bins = np.linspace(-12, 12, 121); gx = np.linspace(-12, 12, 400)
quantities = sorted({n.split("| ")[1] for n in names})
for qn in quantities:
    idx = [j for j, n in enumerate(names) if n.endswith("| " + qn)]
    nc = 4; nr = int(np.ceil(len(idx) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(16, 2.4 * nr), dpi=80, squeeze=False)
    for a, j in zip(axs.ravel(), idx):
        for ver, col in [("raw", "C0"), ("resid8", "C3")]:
            z = rz(d[ver][:, j].astype(float)); z = z[np.isfinite(z)]
            a.hist(np.clip(z, -12, 12), bins=bins, histtype="step", color=col, density=True,
                   label=f"{ver}  >5σ: {np.mean(np.abs(z) > 5) * 100:.1f}%")
        a.plot(gx, np.exp(-gx**2 / 2) / np.sqrt(2 * np.pi), "k:", lw=.8)
        a.set_yscale("log"); a.set_ylim(1e-5, 1); a.set_title(names[j], fontsize=8); a.legend(fontsize=6)
        a.tick_params(labelsize=6)
    for a in axs.ravel()[len(idx):]: a.axis("off")
    fig.suptitle(f"{qn}: pixel-value histograms (robust z; dotted = Gaussian; edge bins = clipped tails)", fontsize=10)
    plt.tight_layout(); fn = qn.replace(" ", "_").replace("/", "").replace("(", "").replace(")", "")
    plt.savefig(f"{OUT}/{fn}.png"); plt.close()

r8 = S[S.version == "resid8"].sort_values("frac_gt5", ascending=False)
print(r8.head(12).round(3).to_string(index=False))
