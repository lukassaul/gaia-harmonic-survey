"""HRD per region, GSP-Phot parameter maps, RV sky harmonic fit, quasar dipole vs Gaia extinction. -> results/spectral/"""
import os, sys, json; sys.path.insert(0, os.getcwd())
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
import gaia_sht as g
OUT = "results/spectral"; R = {}
def gal(level):
    ns = 2**level; t, p = g.nest2ang(ns, np.arange(12*ns*ns)); Vg = g.ang2vec(t, p) @ g.R_ICRS2GAL.T; gt, gp = g.vec2ang(Vg)
    return np.rad2deg(gp) % 360, 90 - np.rad2deg(gt), Vg
# Mollweide raster helper
IW, IH = 800, 400; x = np.linspace(-2*np.sqrt(2), 2*np.sqrt(2), IW); y = np.linspace(np.sqrt(2), -np.sqrt(2), IH); X, Y = np.meshgrid(x, y)
ins = X**2/8 + Y**2/2 <= 1; th = np.arcsin(np.clip(Y/np.sqrt(2), -1, 1)); bb = np.arcsin(np.clip((2*th+np.sin(2*th))/np.pi, -1, 1))
ll = -np.pi*X/(2*np.sqrt(2)*np.cos(th)+1e-12); ins &= np.abs(ll) <= np.pi
Vr = np.stack([np.cos(bb)*np.cos(ll), np.cos(bb)*np.sin(ll), np.sin(bb)], -1)[ins]
_, _, V5 = gal(5); L5 = cKDTree(V5).query(Vr)[1]
def moll(ax, m, title, cmap="viridis", vmin=None, vmax=None):
    img = np.full((IH, IW), np.nan); img[ins] = m[L5]; h = ax.imshow(img, cmap=cmap, vmin=vmin, vmax=vmax); ax.axis("off"); ax.set_title(title, fontsize=9)
    plt.colorbar(h, ax=ax, shrink=.6, orientation="horizontal", pad=.02)
# ---------- 1. HRD ----------
h = pd.read_csv("data/dr3/11_hrd_regions.csv.gz"); h = h[(h.cbin >= -25) & (h.cbin < 225) & (h.mbin >= -50) & (h.mbin < 170)]
def img(df):
    M = np.zeros((220, 250)); np.add.at(M, ((df.mbin + 50).astype(int), (df.cbin + 25).astype(int)), df.n); return M
ALL = img(h); ext = [-0.5, 4.5, 17, -5]
fig, ax = plt.subplots(figsize=(7, 8), dpi=120); ax.imshow(np.log10(ALL + 1), extent=ext, aspect="auto", cmap="magma")
ax.set_xlabel("BP − RP"); ax.set_ylabel(r"$M_G$"); ax.set_title(f"Gaia DR3 HR diagram, {int(ALL.sum()):,} stars (ϖ/σ>10, RUWE<1.4)")
plt.tight_layout(); plt.savefig(f"{OUT}/hrd_all.png"); plt.close()
l0, b0, _ = gal(0); P = ALL / ALL.sum()
fig, axs = plt.subplots(3, 4, figsize=(16, 14), dpi=100)
for k, ax in enumerate(axs.flat):
    Mk = img(h[h.hpx0 == k]); Pk = Mk / Mk.sum(); D = (Pk - P) / np.sqrt(P + 1e-9) * np.sqrt(Mk.sum()) / 30
    sm = np.where(ALL > 30, D, np.nan); ax.imshow(sm, extent=ext, aspect="auto", cmap="RdBu_r", vmin=-3, vmax=3)
    ax.set_title(f"region {k}: (l,b)=({l0[k]:.0f}°,{b0[k]:+.0f}°), {int(Mk.sum()):,}", fontsize=9); ax.set_xlim(-0.5, 4); ax.set_ylim(15, -4)
fig.suptitle("Regional HR diagram minus all-sky (red = over-represented in this region)"); plt.tight_layout(); plt.savefig(f"{OUT}/hrd_regions_diff.png"); plt.close()
# ---------- 2. Astrophysical parameter maps ----------
a = pd.read_csv("data/dr3/12_astroparams_l5.csv.gz")
def agg(df, col, ncol="n"):
    s = np.bincount(df.hpx5.astype(int), weights=df[col].fillna(0), minlength=12288); n = np.bincount(df.hpx5.astype(int), weights=df[ncol], minlength=12288)
    return np.where(n > 0, s / np.maximum(n, 1), np.nan)
near, far = a[a.dkpc == 0], a[a.dkpc >= 1]; AGn, AGf = agg(near, "s_ag"), agg(far, "s_ag")
fig, axs = plt.subplots(3, 2, figsize=(15, 12), dpi=100)
moll(axs[0, 0], AGn, "mean $A_G$, stars < 1 kpc (GSP-Phot)", "inferno", 0, 2); moll(axs[0, 1], AGf, "mean $A_G$, stars 1–8 kpc", "inferno", 0, 3)
moll(axs[1, 0], agg(a, "s_teff"), r"mean $T_{\rm eff}$ [K]", "coolwarm_r", 4500, 7000); moll(axs[1, 1], agg(a, "s_logg"), r"mean $\log g$", "viridis", 3, 4.6)
moll(axs[2, 0], agg(a, "s_mh", "n_mh"), "mean [M/H] (GSP-Phot)", "RdYlBu_r", -1, 0.2)
moll(axs[2, 1], np.where(agg(a, "s_ag") > 0, np.sqrt(np.maximum(agg(a, "s_ag2") - agg(a, "s_ag")**2, 0)), np.nan), "scatter of $A_G$ within pixel", "magma", 0, 1.2)
plt.tight_layout(); plt.savefig(f"{OUT}/astroparams_maps.png"); plt.close()
# ---------- 3. Radial-velocity sky ----------
r = pd.read_csv("data/dr3/13_rv_l5.csv.gz"); lg, bg, _ = gal(5); L, B = np.deg2rad(lg), np.deg2rad(bg); rows = []
fig, axs = plt.subplots(2, 3, figsize=(17, 8), dpi=100); k = 0
for ds in sorted(r.dshell.unique()):
    s = r[r.dshell == ds]; px = s.hpx5.astype(int).values; vr = (s.s_rv/s.n).values; w = s.n.values
    if w.sum() < 2e4: continue
    dist = 10**((ds + .5)/2) / 1000  # kpc at shell centre
    Xd = np.c_[-np.cos(L[px])*np.cos(B[px]), -np.sin(L[px])*np.cos(B[px]), -np.sin(B[px]), dist*np.sin(2*L[px])*np.cos(B[px])**2, dist*np.cos(2*L[px])*np.cos(B[px])**2, np.ones(px.size)]
    c, *_ = np.linalg.lstsq(Xd*np.sqrt(w)[:, None], vr*np.sqrt(w), rcond=None); res = vr - Xd @ c
    rows.append(dict(shell_pc=[round(10**(ds/2)), round(10**((ds+1)/2))], N=int(w.sum()), U=round(c[0], 1), V=round(c[1], 1), W=round(c[2], 1),
                     A_kms_kpc=round(c[3], 1), cos2l_term=round(c[4], 1), K_offset=round(c[5], 2), resid_rms=round(float(np.sqrt(np.average(res**2, weights=w))), 1)))
    if k < 3:
        m = np.full(12288, np.nan); m[px] = vr; moll(axs[0, k], m, f"mean RV, {rows[-1]['shell_pc'][0]}–{rows[-1]['shell_pc'][1]} pc", "RdBu_r", -40, 40)
        m = np.full(12288, np.nan); m[px] = res; moll(axs[1, k], m, "residual after solar motion + rotation fit", "RdBu_r", -20, 20); k += 1
plt.tight_layout(); plt.savefig(f"{OUT}/rv_sky.png"); plt.close(); R["rv_fit_by_shell"] = rows
# ---------- 4. Quasar dipole vs Gaia extinction ----------
exec(open("explore/qso_cmb.py").read().split("c_obs, d_obs = spectrum(n)")[0].split("q = pd.read_csv")[0])
cmb = (264.0, 48.3); sep = lambda p, q: float(np.rad2deg(np.arccos(np.clip(lb2v(*p) @ lb2v(*q), -1, 1))))
up = lambda m5: np.nanmean(m5.reshape(-1, 4), 1)  # level 5 -> 4 (nested)
AG4 = up(np.where(np.isnan(AGf), np.nanmean(AGf), AGf)); AGn4 = up(np.where(np.isnan(AGn), np.nanmean(AGn), AGn))
q = pd.read_csv("data/dr3/05c_qsocand_astro_l4.csv.gz"); s = q[(q.lab_joint.astype(str).str.strip() == "quasar") & (q.gmag < 20) & (q.ptier < 1)]
cnt = np.bincount(s.hpx4.astype(int), weights=s.n, minlength=3072); dq = cnt[mask]/cnt[mask].mean() - 1; Vm = V[mask] @ g.R_ICRS2GAL.T; qd = []
for lab, T in [("none", []), ("A_G far", [AG4[mask]]), ("A_G far+near", [AG4[mask], AGn4[mask]]), ("A_G far+near, squared", [AG4[mask], AGn4[mask], AG4[mask]**2, AGn4[mask]**2])]:
    Xq = np.c_[np.ones(dq.size), Vm, *T]; c, *_ = np.linalg.lstsq(Xq, dq, rcond=None); dv = c[1:4]; A = np.linalg.norm(dv); tt, pp = g.vec2ang(dv/A)
    dr = (float(np.rad2deg(pp) % 360), float(90 - np.rad2deg(tt))); qd.append(dict(template=lab, D=round(A, 4), dir_lb=[round(dr[0]), round(dr[1])], ang_cmb=round(sep(dr, cmb))))
R["quasar_dipole_vs_extinction"] = qd; R["corr_quasar_counts_vs_AG_far"] = round(float(np.corrcoef(dq, AG4[mask])[0, 1]), 2)
json.dump(R, open(f"{OUT}/summary.json", "w"), indent=1); print(json.dumps(R, indent=1))
