"""Per-star histograms (DR3): distribution shapes per quantity, per G bin, and how they vary over 48 sky regions.
For each quantity x G bin: all-sky histogram + every region's normalized histogram (coloured by |b|),
and a sky map of each region's Jensen-Shannon divergence from the all-sky shape (how unusual its distribution is).
Run from repo root: python explore/starhist.py  -> results/starhist/
"""
import os, sys, glob
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
import gaia_sht as g
OUT = "results/starhist"; os.makedirs(OUT, exist_ok=True)
BW = {"parallax": 0.05, "plx_snr": 0.25, "pmra": 0.25, "pmdec": 0.25, "gmag": 0.1, "bp_rp": 0.05,
      "log_ruwe": 0.01, "excess_noise": 0.05, "nobs": 5}
LOGX = {"excess_noise"}
th1, ph1 = g.nest2ang(2, np.arange(48))
gt, gp = g.vec2ang(g.ang2vec(th1, ph1) @ g.R_ICRS2GAL.T); B1 = 90 - np.rad2deg(gt)

# Mollweide raster for level-1 regions
nx = 360; ny = nx // 2
x = np.linspace(-2 * np.sqrt(2), 2 * np.sqrt(2), nx); y = np.linspace(-np.sqrt(2), np.sqrt(2), ny)
X, Y = np.meshgrid(x, y); inside = X**2 / 8 + Y**2 / 2 <= 1
t = np.arcsin(np.clip(Y / np.sqrt(2), -1, 1)); lat = np.arcsin(np.clip((2 * t + np.sin(2 * t)) / np.pi, -1, 1))
lon = -np.pi * X / (2 * np.sqrt(2) * np.cos(t) + 1e-12)
pix_hi = np.arange(12 * 64**2); thh, phh = g.nest2ang(64, pix_hi)
_, near = cKDTree(g.ang2vec(thh, phh)).query((g.ang2vec(np.pi / 2 - lat, lon) @ g.R_ICRS2GAL).reshape(-1, 3))
REG = (pix_hi[near] // (4**5)).reshape(ny, nx)        # level-6 -> level-1 parent
def jsd(p, q):
    m = 0.5 * (p + q)
    def kl(a, b): ok = a > 0; return np.sum(a[ok] * np.log(a[ok] / b[ok]))
    return 0.5 * kl(p, m) + 0.5 * kl(q, m)

rows = []
for f in sorted(glob.glob("data/dr3/07_hist_*.csv.gz")):
    qn = os.path.basename(f)[8:-7]; bw = BW[qn]
    h = pd.read_csv(f).dropna(); h[["hpx1", "gbin", "vbin"]] = h[["hpx1", "gbin", "vbin"]].astype(int)
    gbins = [gb for gb in sorted(h.gbin.unique()) if h[h.gbin == gb].n.sum() > 1e6]
    vb = np.arange(h.vbin.min(), h.vbin.max() + 1); xv = (vb + 0.5) * bw
    fig, axs = plt.subplots(2, len(gbins), figsize=(3.3 * len(gbins), 6.2), dpi=90, squeeze=False)
    for c, gb in enumerate(gbins):
        hg = h[h.gbin == gb]
        cube = np.zeros((48, vb.size))
        np.add.at(cube, (hg.hpx1.values, hg.vbin.values - vb[0]), hg.n.values)
        tot = cube.sum(0); P = tot / tot.sum()
        ax = axs[0, c]
        cmap = plt.get_cmap("coolwarm")
        for r in range(48):
            if cube[r].sum() < 1e4: continue
            ax.plot(xv, cube[r] / cube[r].sum() / bw, color=cmap(min(abs(B1[r]) / 70, 1)), lw=.5, alpha=.6)
        ax.plot(xv, P / bw, "k", lw=1.5)
        ax.set_yscale("log"); ax.set_title(f"{qn}  G {2*gb}-{2*gb+2}", fontsize=9); ax.tick_params(labelsize=7)
        if qn in LOGX: ax.set_xscale("symlog", linthresh=0.1)
        # divergence map
        d = np.array([jsd(cube[r] / cube[r].sum(), P) if cube[r].sum() > 1e4 else np.nan for r in range(48)])
        for r in range(48):
            rows.append(dict(quantity=qn, gbin=gb, region=r, b=round(B1[r], 1), n=int(cube[r].sum()), jsd=d[r]))
        im = d[REG].astype(float); im[~inside] = np.nan
        axs[1, c].imshow(im, origin="lower", cmap="magma"); axs[1, c].axis("off")
        axs[1, c].set_title("region divergence from all-sky shape", fontsize=7)
    fig.suptitle(f"{qn}: per-star distributions in 48 sky regions (blue = low |b|, red = high |b|; black = all sky)", fontsize=10)
    plt.tight_layout(); plt.savefig(f"{OUT}/{qn}.png"); plt.close()
R = pd.DataFrame(rows); R.to_csv(f"{OUT}/region_divergence.csv", index=False)
print(R.sort_values("jsd", ascending=False).head(15).round(4).to_string(index=False))
