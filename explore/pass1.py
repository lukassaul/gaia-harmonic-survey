"""DR3 exploration pass 1: all-sky templates, scalar spectra, quasar frame, stellar kinematics by shell.
Run from repo root: python explore/pass1.py   -> results/pass1/*
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
import gaia_sht as g

OUT = "results/pass1"; os.makedirs(OUT, exist_ok=True)
D = "data/dr3"
report = {}

# ------------------------------------------------------------------ helpers
def pixgeom(nside):
    th, ph = g.nest2ang(nside, np.arange(12 * nside**2))
    return th, ph

_trees = {}
def moll_image(values, nside, frame="gal", nx=1200):
    """Rasterize a nested HEALPix map onto a Mollweide grid (Galactic by default)."""
    if nside not in _trees:
        th, ph = pixgeom(nside); _trees[nside] = cKDTree(g.ang2vec(th, ph))
    ny = nx // 2
    x = np.linspace(-2 * np.sqrt(2), 2 * np.sqrt(2), nx); y = np.linspace(-np.sqrt(2), np.sqrt(2), ny)
    X, Y = np.meshgrid(x, y)
    inside = X**2 / 8 + Y**2 / 2 <= 1
    t = np.arcsin(np.clip(Y / np.sqrt(2), -1, 1))
    lat = np.arcsin(np.clip((2 * t + np.sin(2 * t)) / np.pi, -1, 1))
    lon = -np.pi * X / (2 * np.sqrt(2) * np.cos(t) + 1e-12)   # longitude increasing to the left
    v = g.ang2vec(np.pi / 2 - lat, lon)
    if frame == "gal":
        v = v @ g.R_ICRS2GAL       # galactic -> ICRS
    _, idx = _trees[nside].query(v.reshape(-1, 3))
    img = np.asarray(values, float)[idx].reshape(ny, nx)
    img[~inside] = np.nan
    return img

def show(ax, img, title, cmap="magma", lo=1, hi=99, label=""):
    vmin, vmax = np.nanpercentile(img, [lo, hi])
    im = ax.imshow(img, origin="lower", cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest")
    ax.set_title(title, color="w", fontsize=11); ax.axis("off")
    cb = plt.colorbar(im, ax=ax, orientation="horizontal", fraction=0.046, pad=0.02, shrink=0.7)
    cb.ax.tick_params(colors="w", labelsize=8); cb.set_label(label, color="w", fontsize=8)

def darkfig(r, c, w=14, h=7):
    fig, axs = plt.subplots(r, c, figsize=(w, h), dpi=120)
    fig.patch.set_facecolor("#0b0d12")
    return fig, np.atleast_1d(axs).ravel()

def cross_cl(a, b):
    p = (a * np.conj(b)).real
    return (p[:, 0] + 2 * p[:, 1:].sum(1)) / (2 * np.arange(a.shape[0]) + 1)

def gal_lat(th, ph):
    gt, _ = g.vec2ang(g.ang2vec(th, ph) @ g.R_ICRS2GAL.T); return 90 - np.rad2deg(gt)

def ecl_lat(th, ph):
    et, _ = g.vec2ang(g.ang2vec(th, ph) @ g.R_ICRS2ECL.T); return 90 - np.rad2deg(et)

# ------------------------------------------------------------------ 1. level-6 templates
m = pd.read_csv(f"{D}/01_map_l6.csv.gz")
N6 = 64; th6, ph6 = pixgeom(N6)
full = np.zeros(12 * N6**2); idx = m.hpx6.astype(int).values
def put(col):
    a = np.full(12 * N6**2, np.nan); a[idx] = col; return a
n = put(m.n.values)
maps = {
    "log10 density [src/px]": np.log10(n),
    "mean G [mag]": put(m.s_g / m.n),
    "mean BP-RP [mag]": put(m.s_c / m.n_c),
    "mean good AL obs (scanning law)": put(m.s_nobs / m.n),
    "mean RUWE": put(m.s_ruwe / m.n_ruwe),
    "mean excess noise [mas]": put(m.s_aen / m.n),
}
fig, axs = darkfig(2, 3, 18, 7.5)
cmaps = ["magma", "viridis", "RdYlBu_r", "cividis", "inferno", "inferno"]
for ax, (k, v), cm in zip(axs, maps.items(), cmaps):
    show(ax, moll_image(v, N6), k, cm, label=k)
plt.tight_layout(); plt.savefig(f"{OUT}/01_templates_galactic.png", facecolor=fig.get_facecolor()); plt.close()
report["n_sources_dr3"] = int(m.n.sum())

# ------------------------------------------------------------------ 2. scalar spectra
LMAX = 128
bgal = gal_lat(th6, ph6); mask = np.abs(bgal) > 20
alms = {}
for k in ["log10 density [src/px]", "mean BP-RP [mag]", "mean good AL obs (scanning law)", "mean RUWE"]:
    v = maps[k]; mv = np.where(mask, v - np.nanmean(v[mask]), np.nan)
    alms[k] = g.map2alm(mv, th6, ph6, LMAX)
ell = np.arange(LMAX + 1)
fig, axs = plt.subplots(1, 2, figsize=(14, 4.8), dpi=120)
for k, a in alms.items():
    cl = g.alm2cl(a) / mask.mean()
    axs[0].loglog(ell[1:], (ell * (ell + 1) * cl / (2 * np.pi))[1:] / np.nanvar(maps[k][mask]), label=k)
axs[0].set_xlabel(r"$\ell$"); axs[0].set_ylabel(r"$\ell(\ell+1)C_\ell/2\pi$  / map variance")
axs[0].set_title(r"Scalar spectra, $|b|>20^\circ$"); axs[0].legend(fontsize=8)
nobs_a = alms["mean good AL obs (scanning law)"]
for k in ["log10 density [src/px]", "mean BP-RP [mag]", "mean RUWE"]:
    r = cross_cl(alms[k], nobs_a) / np.sqrt(g.alm2cl(alms[k]) * g.alm2cl(nobs_a))
    axs[1].plot(ell[1:], r[1:], label=k, lw=1)
axs[1].axhline(0, c="k", lw=.5); axs[1].set_xlabel(r"$\ell$"); axs[1].set_ylabel(r"$r_\ell$ with scanning-law map")
axs[1].set_title("Correlation with scanning law, per multipole"); axs[1].legend(fontsize=8)
plt.tight_layout(); plt.savefig(f"{OUT}/02_scalar_spectra.png"); plt.close()

# ------------------------------------------------------------------ 3. quasar frame (agn_cross_id)
q = pd.read_csv(f"{D}/04_qso_l4.csv.gz"); N4 = 16
th4, ph4 = g.nest2ang(N4, q.hpx4.astype(int).values)
mra, mde = q.wx_ra / q.w_ra, q.wx_de / q.w_de            # mas/yr, inverse-variance means
w = 2 / (1 / q.w_ra + 1 / q.w_de)
om, gl = g.rot_glide_fit(th4, ph4, mra.values, mde.values, w.values)
om, gl = om * 1e3, gl * 1e3                                # -> uas/yr
glg = g.R_ICRS2GAL @ gl; tg, pg = g.vec2ang(glg)
# bootstrap errors by resampling pixels
rng = np.random.default_rng(1); boots = []
for _ in range(200):
    k = rng.integers(0, len(q), len(q))
    o, gg = g.rot_glide_fit(th4[k], ph4[k], mra.values[k], mde.values[k], w.values[k]); boots.append(np.r_[o, gg] * 1e3)
err = np.std(boots, 0)
c, lab, P = g.vsh_fit(th4, ph4, mra.values * 1e3, mde.values * 1e3, 6, w.values)
report["qso"] = dict(
    n_qso=int(q.n.sum()),
    rotation_uas_yr=om.round(2).tolist(), rotation_err=err[:3].round(2).tolist(),
    glide_uas_yr=gl.round(2).tolist(), glide_err=err[3:].round(2).tolist(),
    glide_amplitude=float(np.linalg.norm(gl).round(2)),
    glide_dir_gal_l_b_deg=[float(np.rad2deg(pg).round(1)), float((90 - np.rad2deg(tg)).round(1))],
    mean_parallax_uas=float((q.s_plx.sum() / q.n.sum() * 1e3).round(2)),
    vsh_power_uas2={f"{k}{l}": float(v) for (k, l), v in P.items()},
)

# ------------------------------------------------------------------ 4. stellar kinematics per shell
N5 = 32
fits = {}; resid_power = {}
fig, axs = darkfig(1, 3, 20, 4.6)
for ax, sh in zip(axs, ["02a_near", "02b_mid", "02c_far"]):
    s = pd.read_csv(f"{D}/{sh}.csv.gz")
    a = s.groupby("hpx5")[["n", "s_plx", "s_ra", "s_de", "s_ra2", "s_de2"]].sum()
    hp = a.index.astype(int).values; th5, ph5 = g.nest2ang(N5, hp)
    mra, mde, plx = (a.s_ra / a.n).values, (a.s_de / a.n).values, (a.s_plx / a.n).values
    tg5, pg5, mul, mub = g.rotate_field(th5, ph5, mra, mde, g.R_ICRS2GAL)
    l, b = pg5, np.pi / 2 - tg5
    wn = a.n.values.astype(float)
    f = g.kinematic_fit(l, b, mul, mub, plx, w=wn)
    fits[sh] = {k: [round(v, 2), round(e, 3)] for k, (v, e) in f.items()}
    fits[sh]["mean_parallax_mas"] = round(float(np.average(plx, weights=wn)), 3)
    fits[sh]["n_stars"] = int(a.n.sum())
    # residual after kinematic model
    sl, cl_, sb, cb = np.sin(l), np.cos(l), np.sin(b), np.cos(b)
    U, V, W, A, B, C, K = (f[k][0] for k in "UVWABCK")
    ml = (plx * (U * sl - V * cl_) + (A * np.cos(2 * l) - C * np.sin(2 * l) + B) * cb) / g.KAPPA
    mb = (plx * (U * cl_ * sb + V * sl * sb - W * cb) - (A * np.sin(2 * l) + C * np.cos(2 * l) + K) * sb * cb) / g.KAPPA
    rl, rb = mul - ml, mub - mb
    _, _, P = g.vsh_fit(tg5, pg5, rl, rb, 10, wn)
    resid_power[sh] = P
    full5 = np.full(12 * N5**2, np.nan)
    # back to ICRS ordering for imaging: residual amplitude per original pixel
    full5[hp] = np.hypot(rl, rb)
    show(ax, moll_image(full5, N5), f"{sh}: |residual PM| after Sun+Oort model", "inferno", label="mas/yr")
plt.tight_layout(); plt.savefig(f"{OUT}/04_kinematic_residuals.png", facecolor=fig.get_facecolor()); plt.close()
report["shell_fits"] = fits

fig, ax = plt.subplots(figsize=(8, 4.5), dpi=120)
for sh, P in resid_power.items():
    ls = range(1, 11)
    ax.semilogy(ls, [P[("S", l)] / (2 * l + 1) for l in ls], "o-", label=f"{sh} S")
    ax.semilogy(ls, [P[("T", l)] / (2 * l + 1) for l in ls], "s--", label=f"{sh} T")
ax.set_xlabel(r"$\ell$"); ax.set_ylabel(r"$C_\ell$ [(mas/yr)$^2$]"); ax.set_title("VSH power of kinematic residuals (Galactic frame)")
ax.legend(fontsize=7, ncol=3); plt.tight_layout(); plt.savefig(f"{OUT}/05_residual_vsh.png"); plt.close()

json.dump(report, open(f"{OUT}/summary.json", "w"), indent=1)
print(json.dumps(report, indent=1))
