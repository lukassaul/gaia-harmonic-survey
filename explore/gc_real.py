"""Great-circle (pole-space) detector on the real DR3 level-6 maps, with the sandbox-tuned settings:
level 6 (nside 64, lmax 128), Gaussian band sigma = 0.6 deg, l_min = 32.
Null: phase-randomized maps (same C_l, random phases). Pole-space significance z per pole; calibrated top-20 score.
Run from repo root: python explore/gc_real.py -> results/greatcircle/real_dr3_*.png, real_dr3_peaks.csv, real_dr3_summary.csv"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from scipy.special import eval_legendre
import gaia_sht as g
from gaia_sht.sht import SHT
OUT = "results/greatcircle"; os.makedirs(OUT, exist_ok=True)
NS, SIG, LMIN, NNULL = 64, 0.6, 32, 40
S = SHT(NS, 2 * NS); V = g.ang2vec(S.th, S.ph); Vg = V @ g.R_ICRS2GAL.T
_, NB = cKDTree(V).query(V, k=9)
gt, gp = g.vec2ang(Vg); GL, GB = np.rad2deg(gp), 90 - np.rad2deg(gt)
et, ep = g.vec2ang(V @ g.R_ICRS2ECL.T); EB = 90 - np.rad2deg(et)

def kernel(lmax, alpha, sig, n=8000):
    tt = np.linspace(0, np.pi, n); s = np.sin(tt); K = np.exp(-0.5 * ((tt - np.deg2rad(alpha)) / np.deg2rad(sig))**2)
    x = np.cos(tt); P0, P1 = np.ones_like(x), x; out = [2 * np.pi * np.trapezoid(K * s, tt), 2 * np.pi * np.trapezoid(K * x * s, tt)]
    for l in range(2, lmax + 1):
        P0, P1 = P1, ((2 * l - 1) * x * P1 - (l - 1) * P0) / l; out.append(2 * np.pi * np.trapezoid(K * P1 * s, tt))
    return np.array(out)
K = kernel(S.lmax, 90, SIG); K[:LMIN] = 0

m = pd.read_csv("data/dr3/01_map_l6.csv.gz"); idx = m.hpx6.astype(int).values
def full(x):
    o = np.full(S.npix, np.nan); o[idx] = x; return o
MAPS = {"star density (counts)": full(m.n), "mean G": full(m.s_g / m.n), "mean BP-RP": full(m.s_c / m.n_c),
        "scanning law (obs per source)": full(m.s_nobs / m.n), "mean RUWE": full(m.s_ruwe / m.n_ruwe),
        "mean excess noise": full(m.s_aen / m.n)}

def top20(z):
    ismax = np.all(z[:, None] >= z[NB], axis=1); return float(np.sort(z[ismax])[::-1][:20].mean())
def phase_rand(a, rng):
    b = a.copy(); b[:, 1:] = np.abs(a[:, 1:]) * np.exp(2j * np.pi * rng.random(a[:, 1:].shape))
    b[:, 0] = np.abs(a[:, 0]) * rng.choice([-1, 1], a.shape[0]); return b

# Mollweide raster, Galactic
nx = 900; ny = nx // 2
x = np.linspace(-2 * np.sqrt(2), 2 * np.sqrt(2), nx); y = np.linspace(-np.sqrt(2), np.sqrt(2), ny)
X_, Y_ = np.meshgrid(x, y); INS = X_**2 / 8 + Y_**2 / 2 <= 1
t_ = np.arcsin(np.clip(Y_ / np.sqrt(2), -1, 1)); lat = np.arcsin(np.clip((2 * t_ + np.sin(2 * t_)) / np.pi, -1, 1))
lon = -np.pi * X_ / (2 * np.sqrt(2) * np.cos(t_) + 1e-12)
_, MIDX = cKDTree(Vg).query(g.ang2vec(np.pi / 2 - lat, lon).reshape(-1, 3)); MIDX = MIDX.reshape(ny, nx)
def img(v):
    a = np.asarray(v, float)[MIDX]; a[~INS] = np.nan; return a
def moll_xy(l, b):
    l = np.deg2rad(((l + 180) % 360) - 180); b = np.deg2rad(b); t = b.copy() if np.ndim(b) else np.array(b, float)
    for _ in range(40): t = t - (2 * t + np.sin(2 * t) - np.pi * np.sin(b)) / (2 + 2 * np.cos(2 * t) + 1e-12)
    xx = -2 * np.sqrt(2) / np.pi * l * np.cos(t); yy = np.sqrt(2) * np.sin(t)
    return (xx / (2 * np.sqrt(2)) + 1) / 2 * (nx - 1), (yy / np.sqrt(2) + 1) / 2 * (ny - 1)
ECL_POLE = (96.38, 29.81)   # north ecliptic pole in Galactic coordinates

rng = np.random.default_rng(5); summ, peaks = [], []
fig, axs = plt.subplots(len(MAPS), 2, figsize=(16, 3.9 * len(MAPS)), dpi=90); fig.patch.set_facecolor("#07090f")
for r, (name, mp) in enumerate(MAPS.items()):
    f = np.where(np.isfinite(mp), mp, np.nanmedian(mp)); f = f - f.mean()
    a = S.alm(f); h = S.synth(K[:, None] * a)
    hn = np.array([S.synth(K[:, None] * phase_rand(a, rng)) for _ in range(NNULL)])
    mu, sd = hn.mean(0), hn.std(0) + 1e-12; z = (h - mu) / sd
    sc = top20(z); loo = [top20((hn[i] - np.delete(hn, i, 0).mean(0)) / (np.delete(hn, i, 0).std(0) + 1e-12)) for i in range(NNULL)]
    sig = (sc - np.mean(loo)) / np.std(loo)
    ismax = np.all(z[:, None] >= z[NB], axis=1); pk = np.where(ismax & (GB >= 0))[0]; pk = pk[np.argsort(-z[pk])][:10]
    for k in pk: peaks.append(dict(map=name, z=round(z[k], 1), pole_l=round(GL[k], 1), pole_b=round(GB[k], 1), ecl_lat=round(EB[k], 1)))
    # fraction of pole-space excess (z>3) lying within 45 deg of the ecliptic (spin-axis zone) and near the Galactic poles
    hi = z > 3
    summ.append(dict(map=name, calibrated_top20_sig=round(sig, 1), max_z=round(z.max(), 1),
                     frac_hot_in_spin_zone=round(float(np.mean(np.abs(EB[hi]) < 45)) if hi.any() else np.nan, 2),
                     hot_pixels=int(hi.sum())))
    ax = axs[r, 0]; im = img(f); lo, hi_ = np.nanpercentile(im, [1, 99]); ax.imshow(im, origin="lower", cmap="magma", vmin=lo, vmax=hi_)
    ax.set_title(f"DR3 {name}", color="w", fontsize=10); ax.axis("off")
    ax = axs[r, 1]; ax.imshow(img(z), origin="lower", cmap="RdBu_r", vmin=-8, vmax=8); ax.axis("off")
    for (l0, b0), lab in [((0, 90), "GNP"), ((ECL_POLE[0], ECL_POLE[1]), "NEP")]:
        px, py = moll_xy(np.array(l0, float), np.array(b0, float)); ax.plot(px, py, "k+", ms=12, mew=2); ax.text(px + 8, py, lab, fontsize=8)
    ax.set_title(f"pole space (σ={SIG}°, ℓ≥{LMIN}): calibrated score {sig:.1f}, max z {z.max():.1f}", color="w", fontsize=10)
    print(summ[-1], flush=True)
plt.tight_layout(); plt.savefig(f"{OUT}/real_dr3_poles.png", facecolor=fig.get_facecolor())
pd.DataFrame(summ).to_csv(f"{OUT}/real_dr3_summary.csv", index=False); pd.DataFrame(peaks).to_csv(f"{OUT}/real_dr3_peaks.csv", index=False)
print(pd.DataFrame(peaks).groupby("map").head(5).to_string(index=False))
