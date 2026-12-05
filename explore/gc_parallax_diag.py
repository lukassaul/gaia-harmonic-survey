"""Diagnose the elevated great-circle significance of the mid-shell mean-parallax maps.
1) correlation of each map's pole-space z map with the scanning law's; 2) rescore after regressing each map on full
scan-geometry templates (inside the mask). Same detector/surrogates as gc_battery.py.
Run from repo root: python explore/gc_parallax_diag.py -> results/greatcircle/parallax_diag.*"""
import os, sys
sys.path.insert(0, os.getcwd())
src = open("explore/gc_battery.py").read().split('d = np.load("results/battery/maps_scalar.npz"')[0]
src = src.replace("sys.path.insert(0, os.getcwd())", "")
exec(src)
from scipy.spatial import cKDTree as KD
d = np.load("results/battery/maps_scalar.npz", allow_pickle=True); names = list(d["names"]); M = d["raw"].astype(float)
# scan-geometry templates at level 5
s6 = pd.read_csv("data/dr3/06_scan_geometry_l6.csv.gz"); s6["hp"] = (s6.hpx6 // 4).astype(int); a6 = s6.groupby("hp").sum(numeric_only=True)
def full(x):
    o = np.full(S.npix, np.nan); o[x.index.values] = x.values; return o
T = [full(a6[f"s_{k}"] / a6.n) for k in ["nobs", "vis", "k1", "k2", "k3", "k4", "mt"]]
cols = []
for t in T:
    z_ = (t - np.nanmean(t)) / np.nanstd(t); cols += [z_, z_**2]
for i, k in enumerate(["m1", "m2", "m3", "m4"], 1):
    ang = np.deg2rad(full(a6[f"s_{k}"] / a6.n)); cols += [np.sin(i * ang), np.cos(i * ang)]
TT = np.c_[np.ones(S.npix), np.array(cols).T]
rng = np.random.default_rng(21); NN = 30
def score(f0):
    ok = np.isfinite(f0) & np.all(np.isfinite(TT), 1); Wm = W * ok
    f = np.where(ok, f0, 0.0); f = Wm * (f - np.sum(Wm * f) / Wm.sum())
    a = S.alm(f); h = S.synth(K[:, None] * a)
    hn = np.array([S.synth(K[:, None] * S.alm(aaft(a, f, Wm, rng))) for _ in range(NN)])
    z = (h - hn.mean(0)) / (hn.std(0) + 1e-12)
    loo = [top20((hn[i] - np.delete(hn, i, 0).mean(0)) / (np.delete(hn, i, 0).std(0) + 1e-12)) for i in range(NN)]
    return (top20(z) - np.mean(loo)) / np.std(loo), z
def detemplate(f0):
    ok = np.isfinite(f0) & np.all(np.isfinite(TT), 1) & (W > 0)
    c, *_ = np.linalg.lstsq(TT[ok], f0[ok], rcond=None); r = np.full_like(f0, np.nan); r[ok] = f0[ok] - TT[ok] @ c
    R2 = 1 - np.var(r[ok]) / np.var(f0[ok]); return r, R2
s_scan, z_scan = score(M[:, names.index("all | scanning law (obs/src)")])
rows = []
targets = [n for n in names if n.endswith("mean parallax")]
for nm in targets:
    f0 = M[:, names.index(nm)]; s0, z0 = score(f0); r, R2 = detemplate(f0); s1, z1 = score(r)
    corr = np.corrcoef(z0, z_scan)[0, 1]
    rows.append(dict(map=nm, sig_raw=round(s0, 1), corr_with_scanlaw_polemap=round(corr, 2), R2_scan_templates=round(R2, 2), sig_after_templates=round(s1, 1)))
    print(rows[-1], flush=True)
R = pd.DataFrame(rows); R.to_csv(f"{OUT}/parallax_diag.csv", index=False)
# figure for the strongest one
nm = R.sort_values("sig_raw").iloc[-1]["map"]; f0 = M[:, names.index(nm)]
_, z0 = score(f0); r, _ = detemplate(f0); _, z1 = score(r)
nx = 640; ny = 320
xg = np.linspace(-2 * np.sqrt(2), 2 * np.sqrt(2), nx); yg = np.linspace(-np.sqrt(2), np.sqrt(2), ny); X_, Y_ = np.meshgrid(xg, yg); INS = X_**2 / 8 + Y_**2 / 2 <= 1
t_ = np.arcsin(np.clip(Y_ / np.sqrt(2), -1, 1)); lat = np.arcsin(np.clip((2 * t_ + np.sin(2 * t_)) / np.pi, -1, 1)); lon = -np.pi * X_ / (2 * np.sqrt(2) * np.cos(t_) + 1e-12)
Vg = V @ g.R_ICRS2GAL.T; _, MI = KD(Vg).query(g.ang2vec(np.pi / 2 - lat, lon).reshape(-1, 3)); MI = MI.reshape(ny, nx)
def img(v): a = np.asarray(v, float)[MI]; a[~INS] = np.nan; return a
fig, axs = plt.subplots(2, 2, figsize=(15, 7.6), dpi=100); fig.patch.set_facecolor("#07090f")
for ax, v, t, cm, sym in [(axs[0, 0], np.where(W > 0, f0, np.nan), f"{nm} (masked)", "magma", False),
                          (axs[0, 1], z0, f"{nm}: pole space", "RdBu_r", True),
                          (axs[1, 0], z_scan, "scanning law: pole space", "RdBu_r", True),
                          (axs[1, 1], z1, f"{nm} after removing scan-geometry templates: pole space", "RdBu_r", True)]:
    im = img(v)
    if sym: ax.imshow(im, origin="lower", cmap=cm, vmin=-6, vmax=6)
    else: lo, hi = np.nanpercentile(im, [2, 98]); ax.imshow(im, origin="lower", cmap=cm, vmin=lo, vmax=hi)
    ax.set_title(t, color="w", fontsize=10); ax.axis("off")
plt.tight_layout(); plt.savefig(f"{OUT}/parallax_diag.png", facecolor=fig.get_facecolor())
