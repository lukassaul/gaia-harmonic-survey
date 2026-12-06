"""Matched-circle (back-to-back) search in Gaia-only quasar redshift shells. Map: counts smoothed with a 1.5-deg Gaussian and high-passed (l>=10),
|b|>30 mask; S computed over circle points unmasked on BOTH circles (>= 50% coverage). Each radius calibrated against all centres
(median/MAD); plus one shuffled-sky null per shell. -> results/matched/qso_shells.json, qso_shells.png"""
import os, sys, json; sys.path.insert(0, os.getcwd())
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
import gaia_sht as g
from gaia_sht.sht import SHT
from gaia_sht.matched import circle_pts
S = SHT(32, 64); t, p = g.nest2ang(32, np.arange(12288)); V = g.ang2vec(t, p); tree = cKDTree(V)
GB = 90 - np.rad2deg(np.arccos(np.clip((V @ g.R_ICRS2GAL.T)[:, 2], -1, 1))); M = np.abs(GB) > 30
ell = np.arange(65); beam = np.exp(-0.5*ell*(ell+1)*np.deg2rad(1.5)**2)*(ell >= 10)   # high-pass: remove l<10 (dust/selection/latitude symmetry)
d = pd.read_csv("data/dr3/17_qso_zshells_l5.csv.gz"); J = d.lab_joint.astype(str).str.strip() == "quasar"
cent = V[V[:, 2] >= 0]; alphas = np.deg2rad(np.arange(20, 89, 2.5)); K = 128
idx1 = {}; idx2 = {}
for a in alphas:  # precompute pixel indices of circle points for every centre
    P1, P2 = zip(*[circle_pts(n, a, K) for n in cent]); idx1[a] = tree.query(np.concatenate(P1))[1].reshape(len(cent), K); idx2[a] = tree.query(np.concatenate(P2))[1].reshape(len(cent), K)
def Smasked(f1, f2, m):
    out = np.full(len(f1), np.nan)
    for i in range(len(f1)):
        w = m[i]
        if w.mean() < 0.5: continue
        a = np.where(w, f1[i] - f1[i][w].mean(), 0); b = np.where(w, f2[i] - f2[i][w].mean(), 0); den = np.sum(a*a + b*b) + 1e-30
        A = np.fft.fft(a); out[i] = 2*max(np.fft.ifft(np.conj(A)*np.fft.fft(b)).real.max(), np.fft.ifft(np.conj(A)*np.fft.fft(b[::-1])).real.max())/den
    return out
def scan(f):
    Z = np.full((len(cent), len(alphas)), np.nan)
    for j, a in enumerate(alphas):
        i1, i2 = idx1[a], idx2[a]; Z[:, j] = Smasked(f[i1], f[i2], M[i1] & M[i2])
        col = Z[:, j]; med = np.nanmedian(col); mad = 1.4826*np.nanmedian(np.abs(col - med)); Z[:, j] = (col - med)/mad
    return Z
def smooth(c):
    x = np.where(M, c/c[M].mean() - 1, 0); return np.where(M, S.synth(beam[:, None]*S.alm(x)), 0)
rng = np.random.default_rng(17); res = []; fig, axs = plt.subplots(2, 5, figsize=(20, 7), dpi=90)
for k, zb in enumerate(range(1, 11)):
    s = d[J & (d.gmag < 21) & (d.zbin == zb)]; c = np.bincount(s.hpx5.astype(int), weights=s.n, minlength=12288)
    Zd = scan(smooth(c)); cs = c.copy(); cs[M] = rng.permutation(c[M]); Zn = scan(smooth(cs))
    i, j = np.unravel_index(np.nanargmax(Zd), Zd.shape); lb = g.vec2ang(cent[i] @ g.R_ICRS2GAL.T)
    r = dict(z=[zb/4, (zb+1)/4], N_masked=int(c[M].sum()), max_z=round(float(np.nanmax(Zd)), 1), null_max_z=round(float(np.nanmax(Zn)), 1),
             alpha=round(float(np.rad2deg(alphas[j])), 1), axis_lb=[round(float(np.rad2deg(lb[1]) % 360)), round(float(90 - np.rad2deg(lb[0])))])
    res.append(r); print(r, flush=True)
    ax = axs.flat[k]; ax.plot(np.rad2deg(alphas), np.nanmax(Zd, 0), "o-", ms=3, label="data"); ax.plot(np.rad2deg(alphas), np.nanmax(Zn, 0), "x--", ms=3, label="shuffled null")
    ax.set_title(f"z {zb/4:.2f}–{(zb+1)/4:.2f}, N={r['N_masked']:,}", fontsize=9); ax.set_xlabel("α [deg]"); ax.legend(fontsize=7)
plt.suptitle("Back-to-back matched circles in Gaia-only quasar redshift shells: max z over axes per radius"); plt.tight_layout(); plt.savefig("results/matched/qso_shells.png")
json.dump(res, open("results/matched/qso_shells.json", "w"), indent=1)
