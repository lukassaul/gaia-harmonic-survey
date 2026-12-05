"""Descriptive battery (DR3). Every quantity x every bin -> map (level 5), raw and with shared modes removed.

Layer 1 (raw): robust-standardized map, C_l (scalars) / VSH S,T power (vectors), parity split.
Layer 2 (residual): subtract the top-k principal spatial components shared across ALL scalar maps
                    (weighted so the Galactic plane does not dominate), each map with its own coefficients.
Outputs (results/battery/):
  maps_scalar.npz     raw + residual maps (k=3,5,8), names, spatial components
  spectra.csv         C_l per map, raw and residual
  vsh.csv             S/T power per vector map, raw and residual
  sheets/*.png        per-quantity contact sheets: raw | residual(k=5) for every bin
  components.png      the shared spatial modes, corr_*.png map-map correlation per l band
Run from repo root: python explore/battery.py
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from scipy.special import sph_harm_y
from scipy.cluster.hierarchy import linkage, leaves_list
import gaia_sht as g

REL = os.environ.get("RELEASE", "dr3")   # release switch (DR4 confirmation); analysis unchanged
OUT = "results/battery" + ("" if REL == "dr3" else "_" + REL); os.makedirs(f"{OUT}/sheets", exist_ok=True)
D = f"data/{REL}"; NS = 32; NPIX = 12 * NS**2; LMAX = 64; LV = 12
TH, PH = g.nest2ang(NS, np.arange(NPIX))
GT, GP = g.vec2ang(g.ang2vec(TH, PH) @ g.R_ICRS2GAL.T); BGAL = 90 - np.rad2deg(GT)

# ------------------------------------------------------------ fast SHT for this fixed geometry
_thr, _ring = np.unique(np.round(TH, 12), return_inverse=True)
_M = np.arange(LMAX + 1)
_E = np.exp(-1j * np.outer(PH, _M))
_L, _MM = np.meshgrid(np.arange(LMAX + 1), _M, indexing="ij")
_LAM = sph_harm_y(_L[..., None], _MM[..., None], _thr[None, None, :], 0.0).real; _LAM[_MM > _L] = 0
def alm(f):
    f = np.where(np.isfinite(f), f, 0.0)
    Fm = np.zeros((_thr.size, LMAX + 1), complex); np.add.at(Fm, _ring, f[:, None] * _E)
    return (4 * np.pi / NPIX) * np.einsum("lmr,rm->lm", _LAM, Fm)
def cl(a, b=None):
    b = a if b is None else b; p = (a * np.conj(b)).real
    return (p[:, 0] + 2 * p[:, 1:].sum(1)) / (2 * np.arange(a.shape[0]) + 1)

# ------------------------------------------------------------ Mollweide raster (Galactic), index cached
def _moll_idx(nx=520):
    ny = nx // 2
    x = np.linspace(-2 * np.sqrt(2), 2 * np.sqrt(2), nx); y = np.linspace(-np.sqrt(2), np.sqrt(2), ny)
    X, Y = np.meshgrid(x, y); inside = X**2 / 8 + Y**2 / 2 <= 1
    t = np.arcsin(np.clip(Y / np.sqrt(2), -1, 1))
    lat = np.arcsin(np.clip((2 * t + np.sin(2 * t)) / np.pi, -1, 1))
    lon = -np.pi * X / (2 * np.sqrt(2) * np.cos(t) + 1e-12)
    v = g.ang2vec(np.pi / 2 - lat, lon) @ g.R_ICRS2GAL
    _, idx = cKDTree(g.ang2vec(TH, PH)).query(v.reshape(-1, 3))
    return idx.reshape(ny, nx), inside
MIDX, MIN = _moll_idx()
def img(m):
    a = np.asarray(m, float)[MIDX]; a[~MIN] = np.nan; return a

# ------------------------------------------------------------ inventory
maps, names = [], []
def add(name, m):
    names.append(name); maps.append(np.asarray(m, float))

m1 = pd.read_csv(f"{D}/01_map_l6.csv.gz"); m1["hp"] = (m1.hpx6 // 4).astype(int)
a1 = m1.groupby("hp").sum(numeric_only=True)
def full(series):
    out = np.full(NPIX, np.nan); out[series.index.values] = series.values; return out
add("all | log density", np.log10(full(a1.n)))
add("all | mean G", full(a1.s_g / a1.n))
add("all | mean BP-RP", full(a1.s_c / a1.n_c))
add("all | scanning law (obs/src)", full(a1.s_nobs / a1.n))
add("all | mean RUWE", full(a1.s_ruwe / a1.n_ruwe))
add("all | mean excess noise", full(a1.s_aen / a1.n))

GBINS = {"G<16": lambda b: b <= 7, "G16-18": lambda b: b == 8, "G18-20": lambda b: b == 9, "G>20": lambda b: b >= 10}
CBINS = {"blue": lambda c: c <= 0, "red": lambda c: c >= 1}
vec = {}   # name -> (east, north) mas/yr in ICRS
cols = ["n", "s_plx", "s_g", "s_c", "s_ra", "s_ra2", "s_ra3", "s_ra4", "s_de", "s_de2", "s_de3", "s_de4", "s_ruwe", "s_aen"]
for sh in ["02a_near", "02b_mid", "02c_far"]:
    s = pd.read_csv(f"{D}/{sh}.csv.gz"); s["hpx5"] = s.hpx5.astype(int)
    tag = sh.split("_")[1]
    sels = {"all": np.ones(len(s), bool)}
    sels.update({k: f(s.gbin) for k, f in GBINS.items()}); sels.update({k: f(s.cbin) for k, f in CBINS.items()})
    for bn, sel in sels.items():
        a = s[sel].groupby("hpx5")[cols].sum(); a = a[a.n >= 5]; n = a.n
        pre = f"{tag} {bn} |"
        add(f"{pre} log density", np.log10(full(n)))
        add(f"{pre} mean parallax", full(a.s_plx / n))
        add(f"{pre} mean G", full(a.s_g / n))
        add(f"{pre} mean BP-RP", full(a.s_c / n))
        mr, md = a.s_ra / n, a.s_de / n
        v2r, v2d = a.s_ra2 / n - mr**2, a.s_de2 / n - md**2
        add(f"{pre} PM dispersion", full(np.sqrt(0.5 * (v2r + v2d))))
        def kurt(s1, s2, s3, s4):
            mu = s1 / n; m2 = s2 / n - mu**2; m4 = s4 / n - 4 * mu * s3 / n + 6 * mu**2 * s2 / n - 3 * mu**4
            return m4 / m2**2 - 3
        add(f"{pre} PM kurtosis", full(0.5 * (kurt(a.s_ra, a.s_ra2, a.s_ra3, a.s_ra4) + kurt(a.s_de, a.s_de2, a.s_de3, a.s_de4))))
        add(f"{pre} mean RUWE", full(a.s_ruwe / n))
        add(f"{pre} mean excess noise", full(a.s_aen / n))
        vec[f"{tag} {bn} | mean PM"] = (full(mr), full(md))
X = np.array(maps).T                      # (npix, nmaps)
print(f"{X.shape[1]} scalar maps, {len(vec)} vector maps")

# ------------------------------------------------------------ robust standardization + weighted PCA
med = np.nanmedian(X, 0); mad = 1.4826 * np.nanmedian(np.abs(X - med), 0); mad[mad == 0] = 1
Z = (X - med) / mad
valid = np.isfinite(Z); Zf = np.where(valid, Z, 0.0)
Zf = np.clip(Zf, -20, 20)                 # keep a few extreme pixels (clusters, LMC) from driving modes
w = np.where(np.abs(BGAL) > 20, 1.0, 0.2)  # down-weight the plane
sw = np.sqrt(w)[:, None]
U, S, Vt = np.linalg.svd(Zf * sw, full_matrices=False)
var_frac = S**2 / np.sum(S**2)
resid = {}
for k in (3, 5, 8):
    Uk = U[:, :k]
    R = (Zf * sw - Uk @ (Uk.T @ (Zf * sw))) / sw
    R[~valid] = np.nan; resid[k] = R
comps = U[:, :8] / sw                     # spatial modes in sky space
np.savez_compressed(f"{OUT}/maps_scalar.npz", names=np.array(names), raw=Z.astype(np.float32),
                    resid3=resid[3].astype(np.float32), resid5=resid[5].astype(np.float32), resid8=resid[8].astype(np.float32),
                    components=comps.astype(np.float32), var_frac=var_frac, loadings=Vt[:8])

# ------------------------------------------------------------ spectra
rows = []; A_raw, A_res = [], []
for j, nm in enumerate(names):
    ar, a5 = alm(Z[:, j] - np.nanmean(Z[:, j])), alm(resid[5][:, j])
    A_raw.append(ar); A_res.append(a5)
    cr, c5 = cl(ar), cl(a5); c3 = cl(alm(resid[3][:, j])); c8 = cl(alm(resid[8][:, j]))
    for l in range(1, LMAX + 1):
        rows.append((nm, l, cr[l], c3[l], c5[l], c8[l]))
spec = pd.DataFrame(rows, columns=["map", "l", "C_raw", "C_res3", "C_res5", "C_res8"]); spec.to_csv(f"{OUT}/spectra.csv", index=False)

# parity: fraction of power in even l (l>=2), raw vs residual
sp = spec[spec.l >= 2].copy(); wl = 2 * sp.l + 1
sp["Praw"], sp["Pres"], sp["even"] = sp.C_raw * wl, sp.C_res5 * wl, sp.l % 2 == 0
tot = sp.groupby("map")[["Praw", "Pres"]].sum(); ev = sp[sp.even].groupby("map")[["Praw", "Pres"]].sum()
summary = pd.DataFrame({
    "var_explained_by_top5": [1 - np.nansum(resid[5][:, j]**2 * w) / np.nansum(Zf[:, j]**2 * w) for j in range(len(names))],
    "even_frac_raw": (ev.Praw / tot.Praw).reindex(names).values,
    "even_frac_res5": (ev.Pres / tot.Pres).reindex(names).values,
}, index=names)
summary.round(3).to_csv(f"{OUT}/map_summary.csv")

# ------------------------------------------------------------ map-map correlation per l band
BANDS = {"l1-3": (1, 3), "l4-10": (4, 10), "l11-30": (11, 30), "l31-64": (31, 64)}
def corrmat(A, lo, hi):
    n = len(A); C = np.zeros((n, n)); P = np.array([cl(a) for a in A])
    for i in range(n):
        for j in range(i, n):
            x = cl(A[i], A[j]); num = np.sum(((2 * np.arange(LMAX + 1) + 1) * x)[lo:hi + 1])
            den = np.sqrt(np.sum(((2 * np.arange(LMAX + 1) + 1) * P[i])[lo:hi + 1]) * np.sum(((2 * np.arange(LMAX + 1) + 1) * P[j])[lo:hi + 1]))
            C[i, j] = C[j, i] = num / den if den > 0 else 0
    return C
order = None
for which, A in [("raw", A_raw), ("res5", A_res)]:
    fig, axs = plt.subplots(1, 4, figsize=(28, 7.5), dpi=90)
    for ax, (bn, (lo, hi)) in zip(axs, BANDS.items()):
        C = corrmat(A, lo, hi)
        if order is None: order = leaves_list(linkage(1 - np.abs(C[np.triu_indices(len(C), 1)]), "average"))
        ax.imshow(C[np.ix_(order, order)], cmap="RdBu_r", vmin=-1, vmax=1); ax.set_title(f"{which}: {bn}")
        ax.set_xticks([]); ax.set_yticks(range(len(order))); ax.set_yticklabels([names[i] for i in order], fontsize=3.2)
    plt.tight_layout(); plt.savefig(f"{OUT}/corr_{which}.png"); plt.close()

# ------------------------------------------------------------ figures: components + per-quantity sheets
fig, axs = plt.subplots(2, 4, figsize=(20, 5.5), dpi=110); fig.patch.set_facecolor("#0b0d12")
for i, ax in enumerate(axs.ravel()):
    im = img(comps[:, i]); v = np.nanpercentile(np.abs(im), 99)
    ax.imshow(im, origin="lower", cmap="RdBu_r", vmin=-v, vmax=v); ax.axis("off")
    top = np.argsort(-np.abs(Vt[i]))[:3]
    ax.set_title(f"mode {i+1} ({100*var_frac[i]:.1f}%)\n" + "; ".join(names[t][:28] for t in top), color="w", fontsize=7)
plt.tight_layout(); plt.savefig(f"{OUT}/components.png", facecolor=fig.get_facecolor()); plt.close()

quantities = sorted({n.split("| ")[1] for n in names})
for qn in quantities:
    idx = [j for j, n in enumerate(names) if n.endswith("| " + qn)]
    nr = len(idx)
    fig, axs = plt.subplots(nr, 3, figsize=(13, 2.15 * nr), dpi=80, gridspec_kw=dict(width_ratios=[1, 1, .8]))
    axs = np.atleast_2d(axs); fig.patch.set_facecolor("white")
    for r, j in enumerate(idx):
        for c, (m, lab) in enumerate([(Z[:, j], "raw (robust z)"), (resid[5][:, j], "minus 5 shared modes")]):
            im = img(m); lo, hi = np.nanpercentile(im, [1, 99])
            axs[r, c].imshow(im, origin="lower", cmap="magma" if c == 0 else "RdBu_r",
                             vmin=lo if c == 0 else -max(abs(lo), abs(hi)), vmax=hi if c == 0 else max(abs(lo), abs(hi)))
            axs[r, c].axis("off"); axs[r, c].set_title(f"{names[j]} — {lab}", fontsize=7)
        d = spec[spec["map"] == names[j]]
        axs[r, 2].loglog(d.l, d.C_raw, lw=1, label="raw"); axs[r, 2].loglog(d.l, d.C_res5, lw=1, label="resid k=5")
        axs[r, 2].tick_params(labelsize=6); axs[r, 2].legend(fontsize=5)
    plt.tight_layout(); fn = qn.replace(" ", "_").replace("/", "").replace("(", "").replace(")", "")
    plt.savefig(f"{OUT}/sheets/{fn}.png"); plt.close()

# ------------------------------------------------------------ vector maps: VSH raw and with shared vector modes removed
vnames = list(vec)
VE = np.array([vec[k][0] for k in vnames]).T; VN = np.array([vec[k][1] for k in vnames]).T
V = np.vstack([VE, VN])                                   # (2 npix, nvec)
vvalid = np.isfinite(V); Vf = np.where(vvalid, V, 0.0)
sc = np.nanstd(V, 0); Vs = Vf / sc
ww2 = np.r_[w, w][:, None]
Uv, Sv, _ = np.linalg.svd(Vs * np.sqrt(ww2), full_matrices=False)
Ukv = Uv[:, :3]; VR = ((Vs * np.sqrt(ww2) - Ukv @ (Ukv.T @ (Vs * np.sqrt(ww2)))) / np.sqrt(ww2)) * sc
XV, labs = g.vsh_design(TH, PH, LV)
vrows = []
for j, nm in enumerate(vnames):
    for which, field in [("raw", V[:, j]), ("res3", VR[:, j])]:
        e, n = field[:NPIX], field[NPIX:]; ok = np.isfinite(e) & np.isfinite(n)
        okk = np.r_[ok, ok]
        c, *_ = np.linalg.lstsq(XV[okk], np.r_[e[ok], n[ok]], rcond=None)
        P = {}
        for (kk, l, m), ci in zip(labs, c): P[(kk, l)] = P.get((kk, l), 0) + ci**2
        for (kk, l), pv in P.items(): vrows.append((nm, which, kk, l, pv / (2 * l + 1)))
pd.DataFrame(vrows, columns=["map", "version", "kind", "l", "C"]).to_csv(f"{OUT}/vsh.csv", index=False)

json.dump(dict(n_scalar=len(names), n_vector=len(vnames), var_frac_top8=var_frac[:8].round(4).tolist(),
               vector_var_frac_top5=(Sv[:5]**2 / np.sum(Sv**2)).round(4).tolist()),
          open(f"{OUT}/summary.json", "w"), indent=1)
print(json.load(open(f"{OUT}/summary.json")))

# ------------------------------------------------------------ mean-PM sheet (vectors, Galactic frame)
vs = pd.read_csv(f"{OUT}/vsh.csv")
GTH, GPH = g.vec2ang(g.ang2vec(TH, PH) @ g.R_ICRS2GAL.T)
mx = (lambda lon: -np.where(lon > np.pi, lon - 2 * np.pi, lon))(GPH); my = np.pi / 2 - GTH
def moll_xy(lon, lat):
    t = lat.copy()
    for _ in range(30):
        t -= (2 * t + np.sin(2 * t) - np.pi * np.sin(lat)) / (2 + 2 * np.cos(2 * t) + 1e-12)
    return 2 * np.sqrt(2) / np.pi * lon * np.cos(t), np.sqrt(2) * np.sin(t)
PX, PY = moll_xy(mx, my)
pick = np.arange(0, NPIX, 23)
fig, axs = plt.subplots(len(vnames), 3, figsize=(15, 2.5 * len(vnames)), dpi=80, gridspec_kw=dict(width_ratios=[1, 1, .8]))
for r, nm in enumerate(vnames):
    j = vnames.index(nm)
    for c, (field, lab) in enumerate([(V[:, j], "raw"), (VR[:, j], "minus 3 shared vector modes")]):
        e, n = field[:NPIX], field[NPIX:]
        _, _, ml, mb = g.rotate_field(TH, PH, np.nan_to_num(e), np.nan_to_num(n), g.R_ICRS2GAL)
        amp = np.hypot(ml, mb); amp[~np.isfinite(e)] = np.nan
        im = img(amp); ax = axs[r, c]
        ax.imshow(im, origin="lower", cmap="viridis", vmin=0, vmax=np.nanpercentile(im, 99),
                  extent=[-2 * np.sqrt(2), 2 * np.sqrt(2), -np.sqrt(2), np.sqrt(2)])
        ok = pick[np.isfinite(amp[pick])]
        ax.quiver(PX[ok], PY[ok], -ml[ok], mb[ok], color="w", scale=np.nanpercentile(amp, 95) * 40, width=0.0015)
        ax.axis("off"); ax.set_title(f"{nm} — {lab}  (colour = |PM| mas/yr, arrows = direction)", fontsize=7)
    dd = vs[vs["map"] == nm]
    for ver, ls in [("raw", "-"), ("res3", "--")]:
        for kind, col in [("S", "C0"), ("T", "C3")]:
            q = dd[(dd.version == ver) & (dd.kind == kind)].sort_values("l")
            axs[r, 2].semilogy(q.l, q.C, ls, c=col, lw=1, label=f"{kind} {ver}")
    axs[r, 2].tick_params(labelsize=6); axs[r, 2].legend(fontsize=5, ncol=2)
plt.tight_layout(); plt.savefig(f"{OUT}/sheets/mean_PM.png"); plt.close()
