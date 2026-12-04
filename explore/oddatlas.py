"""Odd-part atlas: the antipodally antisymmetric part of every battery map.

Scalars: o(n) = [f(n) - f(-n)] / 2. The scanning law and anything depending only on |b| cancel exactly.
          Shared odd modes (weighted SVD over all odd maps) are found and removed -> map-specific odd residual.
Vectors:  the antipodal 'clean' part  v_c(n) = [v(n) + v(-n)] / 2 (3-D), i.e. VSH S at odd l and T at even l.
          Scanning-symmetric systematics, Oort A (S2) and Oort B (T1) cancel; the solar reflex (S1) survives.
Outputs results/oddatlas/: components.png, sheets/<quantity>.png, vectors.png, odd_tails.csv, odd_summary.csv
Run after battery.py: python explore/oddatlas.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
import gaia_sht as g
exec(open(os.path.join(os.path.dirname(__file__), "_sht32.py")).read())
OUT = "results/oddatlas"; os.makedirs(f"{OUT}/sheets", exist_ok=True)
V3 = g.ang2vec(TH, PH); _, ANTI = cKDTree(V3).query(-V3)
GT, GP = g.vec2ang(V3 @ g.R_ICRS2GAL.T); L = np.rad2deg(GP); B = 90 - np.rad2deg(GT)

nx = 520; ny = nx // 2
x = np.linspace(-2 * np.sqrt(2), 2 * np.sqrt(2), nx); y = np.linspace(-np.sqrt(2), np.sqrt(2), ny)
X, Y = np.meshgrid(x, y); INSIDE = X**2 / 8 + Y**2 / 2 <= 1
t = np.arcsin(np.clip(Y / np.sqrt(2), -1, 1)); lat = np.arcsin(np.clip((2 * t + np.sin(2 * t)) / np.pi, -1, 1))
lon = -np.pi * X / (2 * np.sqrt(2) * np.cos(t) + 1e-12)
_, MIDX = cKDTree(V3).query((g.ang2vec(np.pi / 2 - lat, lon) @ g.R_ICRS2GAL).reshape(-1, 3)); MIDX = MIDX.reshape(ny, nx)
def img(m):
    a = np.asarray(m, float)[MIDX]; a[~INSIDE] = np.nan; return a
def show(ax, m, title, sym=True):
    im = img(m); v = np.nanpercentile(np.abs(im), 99) if sym else None
    ax.imshow(im, origin="lower", cmap="RdBu_r" if sym else "magma", vmin=-v if sym else None, vmax=v if sym else None)
    ax.axis("off"); ax.set_title(title, fontsize=7)

d = np.load("results/battery/maps_scalar.npz", allow_pickle=True); names = list(d["names"])
Z = d["raw"].astype(float)
O = (Z - Z[ANTI]) / 2                                   # NaN where either side missing
valid = np.isfinite(O)
# robust-scale each odd map, weighted SVD (plane down-weighted so a few plane pixels don't dominate)
med = np.nanmedian(np.abs(O), 0); med[med == 0] = 1
On = np.where(valid, np.clip(O / med, -30, 30), 0.0)
w = np.where(np.abs(B) > 15, 1.0, 0.3); sw = np.sqrt(w)[:, None]
U, S, Vt = np.linalg.svd(On * sw, full_matrices=False); vf = S**2 / np.sum(S**2)
K = 5
R = (On * sw - U[:, :K] @ (U[:, :K].T @ (On * sw))) / sw; R[~valid] = np.nan
comps = U[:, :8] / sw

# components figure
fig, axs = plt.subplots(2, 4, figsize=(20, 5.5), dpi=110)
for i, ax in enumerate(axs.ravel()):
    top = np.argsort(-np.abs(Vt[i]))[:3]
    show(ax, comps[:, i], f"odd mode {i+1} ({100*vf[i]:.1f}%)\n" + "; ".join(names[k][:26] for k in top))
plt.tight_layout(); plt.savefig(f"{OUT}/components.png"); plt.close()

# spectra (odd l only are non-zero by construction) and sheets
rows, tails = [], []
quantities = sorted({n.split("| ")[1] for n in names})
for qn in quantities:
    idx = [j for j, n in enumerate(names) if n.endswith("| " + qn)]
    fig, axs = plt.subplots(len(idx), 3, figsize=(13, 2.15 * len(idx)), dpi=80, squeeze=False,
                            gridspec_kw=dict(width_ratios=[1, 1, .8]))
    for r, j in enumerate(idx):
        o, res = np.where(valid[:, j], On[:, j], np.nan), R[:, j]
        show(axs[r, 0], o, f"{names[j]} — odd part")
        show(axs[r, 1], res, f"{names[j]} — odd minus {K} shared odd modes")
        co, cr = cl(alm(o)), cl(alm(res)); ll = np.arange(1, LMAX + 1, 2)
        axs[r, 2].loglog(ll, co[ll], lw=1, label="odd"); axs[r, 2].loglog(ll, cr[ll], lw=1, label="odd resid")
        axs[r, 2].tick_params(labelsize=6); axs[r, 2].legend(fontsize=5)
        zr = res / (1.4826 * np.nanmedian(np.abs(res - np.nanmedian(res))))
        rows.append(dict(map=names[j], odd_var_frac=np.nanvar(O[:, j]) / np.nanvar(Z[:, j]),
                         shared_frac=1 - np.nansum(R[:, j]**2 * w) / np.nansum(On[:, j]**2 * w),
                         n_gt5=int(np.nansum(np.abs(zr) > 5)), C1=co[1], C3=co[3]))
        for k in np.argsort(-np.nan_to_num(np.abs(zr)))[:6:2]:    # antipodal pairs come in twos: keep one of each
            tails.append(dict(map=names[j], z=round(zr[k], 1), l=round(L[k], 1), b=round(B[k], 1)))
    plt.tight_layout(); plt.savefig(f"{OUT}/sheets/{qn.replace(' ', '_').replace('/', '').replace('(', '').replace(')', '')}.png"); plt.close()
pd.DataFrame(rows).round(4).to_csv(f"{OUT}/odd_summary.csv", index=False)
pd.DataFrame(tails).to_csv(f"{OUT}/odd_tails.csv", index=False)

# vectors: antipodal 'clean' part of each mean-PM map (from the battery's shell files)
D = "data/dr3"; vnames, VC = [], []
for sh in ["02a_near", "02b_mid", "02c_far"]:
    s = pd.read_csv(f"{D}/{sh}.csv.gz"); s["hpx5"] = s.hpx5.astype(int)
    a = s.groupby("hpx5")[["n", "s_ra", "s_de"]].sum(); a = a[a.n >= 5]
    e = np.full(NPIX, np.nan); n_ = np.full(NPIX, np.nan)
    e[a.index.values] = (a.s_ra / a.n).values; n_[a.index.values] = (a.s_de / a.n).values
    ee, en = g.basis(TH, PH); v = e[:, None] * ee + n_[:, None] * en
    vc = 0.5 * (v + v[ANTI]); vnames.append(sh.split("_")[1]); VC.append(vc)
fig, axs = plt.subplots(1, 3, figsize=(20, 4.6), dpi=100)
for ax, nm, vc in zip(axs, vnames, VC):
    ee, en = g.basis(TH, PH); ce, cn = np.sum(vc * ee, 1), np.sum(vc * en, 1)
    _, _, ml, mb = g.rotate_field(TH, PH, np.nan_to_num(ce), np.nan_to_num(cn), g.R_ICRS2GAL)
    amp = np.hypot(ml, mb); amp[~np.isfinite(ce)] = np.nan
    show(ax, amp, f"{nm}: antipodally clean PM part |v_c| (S odd l + T even l) [mas/yr]", sym=False)
plt.tight_layout(); plt.savefig(f"{OUT}/vectors.png"); plt.close()
print("odd modes var frac:", vf[:8].round(3))
print(pd.DataFrame(rows).sort_values("shared_frac").head(10).round(3).to_string(index=False))
