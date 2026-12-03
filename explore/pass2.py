"""DR3 exploration pass 2:
 (a) quasar VSH power vs a noise Monte Carlo, split by even/odd l (odd l ~ free of scanning-law imprint)
 (b) stellar kinematics with latitude-banded Sun+Oort model (absorbs asymmetric drift), residual VSH vs noise
Run from repo root: python explore/pass2.py  -> results/pass2/*
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import gaia_sht as g

OUT = "results/pass2"; os.makedirs(OUT, exist_ok=True)
D = "data/dr3"; rng = np.random.default_rng(7); report = {}

def vsh_power_lsq(X, labels, e, n, w):
    y = np.concatenate([e, n]); ww = np.sqrt(np.concatenate([w, w]))
    c, *_ = np.linalg.lstsq(X * ww[:, None], y * ww, rcond=None)
    P = {}
    for (k, l, m), ci in zip(labels, c): P[(k, l)] = P.get((k, l), 0) + ci**2
    return P

def noise_mc(X, labels, sig, w, nsim=200):
    sims = []
    for _ in range(nsim):
        sims.append(vsh_power_lsq(X, labels, rng.normal(0, sig), rng.normal(0, sig), w))
    keys = sims[0].keys()
    return {k: np.array([s[k] for s in sims]) for k in keys}

def plot_vs_noise(ax, P, sims, lmax, title, unit):
    for kind, mk, col in [("S", "o", "C0"), ("T", "s", "C3")]:
        ls = np.arange(1, lmax + 1)
        obs = np.array([P[(kind, l)] / (2 * l + 1) for l in ls])
        med = np.array([np.median(sims[(kind, l)]) / (2 * l + 1) for l in ls])
        p99 = np.array([np.percentile(sims[(kind, l)], 99) / (2 * l + 1) for l in ls])
        ax.semilogy(ls, obs, mk + "-", c=col, label=f"{kind} observed")
        ax.fill_between(ls, med * 0 + 1e-30, p99, color=col, alpha=.12)
        ax.semilogy(ls, med, ":", c=col, label=f"{kind} noise median (band: <99%)")
    for l in range(1, lmax + 1, 2): ax.axvspan(l - .5, l + .5, color="k", alpha=.04, lw=0)
    ax.set_xlabel(r"$\ell$  (shaded = odd)"); ax.set_ylabel(f"$C_\\ell$ [{unit}]"); ax.set_title(title, fontsize=10)
    ax.legend(fontsize=7)

# ---------------------------------------------------------------- (a) quasars
q = pd.read_csv(f"{D}/04_qso_l4.csv.gz")
th, ph = g.nest2ang(16, q.hpx4.astype(int).values)
mra, mde = (q.wx_ra / q.w_ra).values * 1e3, (q.wx_de / q.w_de).values * 1e3      # uas/yr
sig_formal = np.sqrt(0.5 * (1 / q.w_ra + 1 / q.w_de)).values * 1e3
# empirical per-pixel error of the mean from the scatter of individual quasars
var_ra = (q.s_ra2 / q.n - (q.s_ra / q.n) ** 2) / q.n
var_de = (q.s_de2 / q.n - (q.s_de / q.n) ** 2) / q.n
sig_emp_unw = np.sqrt(0.5 * (var_ra + var_de)).values * 1e3
LQ = 10
X, labels = g.vsh_design(th, ph, LQ)
# remove the l=1 glide/rotation first is unnecessary: VSH fit includes l=1
w = 1 / sig_formal**2
Pq = vsh_power_lsq(X, labels, mra, mde, w)
# residual chi2 tells whether formal errors are realistic
c, *_ = np.linalg.lstsq(X * np.sqrt(np.r_[w, w])[:, None], np.r_[mra, mde] * np.sqrt(np.r_[w, w]), rcond=None)
res = np.r_[mra, mde] - X @ c
chi2_dof = float(np.sum(res**2 * np.r_[w, w]) / (2 * len(q) - X.shape[1]))
infl = np.sqrt(chi2_dof)
sims = noise_mc(X, labels, sig_formal * infl, w)
fig, ax = plt.subplots(figsize=(8, 4.8), dpi=120)
plot_vs_noise(ax, Pq, sims, LQ, f"DR3 quasars (agn_cross_id, 1.61M): VSH power vs noise  [errors x{infl:.2f}]", r"($\mu$as/yr)$^2$")
plt.tight_layout(); plt.savefig(f"{OUT}/a_qso_vsh_vs_noise.png"); plt.close()
qrows = []
for kind in "ST":
    for l in range(1, LQ + 1):
        s = sims[(kind, l)]; o = Pq[(kind, l)]
        qrows.append(dict(kind=kind, l=l, parity="odd" if l % 2 else "even", C_obs=o / (2 * l + 1),
                          C_noise_med=np.median(s) / (2 * l + 1), p_value=float((s >= o).mean())))
qdf = pd.DataFrame(qrows); qdf.to_csv(f"{OUT}/a_qso_vsh_table.csv", index=False)
report["qso"] = dict(chi2_per_dof_formal=round(chi2_dof, 3), error_inflation=round(infl, 3),
                     exceed_99pct=qdf[qdf.p_value < 0.01][["kind", "l", "parity", "p_value"]].to_dict("records"))

# ---------------------------------------------------------------- (b) stars, latitude-banded model
BANDS = [0, 10, 20, 30, 45, 60, 90]
fig, axs = plt.subplots(1, 3, figsize=(19, 4.8), dpi=120)
for ax, sh in zip(axs, ["02a_near", "02b_mid", "02c_far"]):
    s = pd.read_csv(f"{D}/{sh}.csv.gz")
    a = s.groupby("hpx5")[["n", "s_plx", "s_ra", "s_de", "s_ra2", "s_de2"]].sum()
    hp = a.index.astype(int).values; th5, ph5 = g.nest2ang(32, hp)
    nn = a.n.values.astype(float)
    mra, mde, plx = (a.s_ra / nn).values, (a.s_de / nn).values, (a.s_plx / nn).values
    tg, pgal, mul, mub = g.rotate_field(th5, ph5, mra, mde, g.R_ICRS2GAL)
    l, b = pgal, np.pi / 2 - tg
    absb = np.abs(np.rad2deg(b))
    rl, rb = np.full_like(mul, np.nan), np.full_like(mub, np.nan)
    for lo, hi in zip(BANDS[:-1], BANDS[1:]):
        for north in (True, False):
            sel = (absb >= lo) & (absb < hi) & ((b > 0) == north)
            if sel.sum() < 30: continue
            f = g.kinematic_fit(l[sel], b[sel], mul[sel], mub[sel], plx[sel], w=nn[sel])
            U, V, W, A, B, C, K = (f[k][0] for k in "UVWABCK")
            L, Bb, P_ = l[sel], b[sel], plx[sel]
            ml = (P_ * (U * np.sin(L) - V * np.cos(L)) + (A * np.cos(2 * L) - C * np.sin(2 * L) + B) * np.cos(Bb)) / g.KAPPA
            mb = (P_ * (U * np.cos(L) * np.sin(Bb) + V * np.sin(L) * np.sin(Bb) - W * np.cos(Bb))
                  - (A * np.sin(2 * L) + C * np.cos(2 * L) + K) * np.sin(Bb) * np.cos(Bb)) / g.KAPPA
            rl[sel], rb[sel] = mul[sel] - ml, mub[sel] - mb
    # noise: empirical per-pixel error of the mean (stellar velocity dispersion / sqrt(n))
    vr = (a.s_ra2 / nn - mra**2) / nn; vd = (a.s_de2 / nn - mde**2) / nn
    sig = np.sqrt(0.5 * (vr + vd)).values
    ok = np.isfinite(rl) & np.isfinite(sig) & (sig > 0)
    Xs, labs = g.vsh_design(tg[ok], pgal[ok], 12)
    Ps = vsh_power_lsq(Xs, labs, rl[ok], rb[ok], 1 / sig[ok]**2)
    simsS = noise_mc(Xs, labs, sig[ok], 1 / sig[ok]**2, nsim=60)
    plot_vs_noise(ax, Ps, simsS, 12, f"{sh}: residual VSH after banded Sun+Oort model", r"(mas/yr)$^2$")
    ratio = {f"{k}{l}": round(Ps[(k, l)] / np.median(simsS[(k, l)]), 1) for k in "ST" for l in range(1, 13)}
    report[sh] = dict(residual_rms_mas_yr=round(float(np.sqrt(np.nanmean(rl**2 + rb**2))), 3),
                      power_over_noise=ratio)
plt.tight_layout(); plt.savefig(f"{OUT}/b_star_residual_vsh_vs_noise.png"); plt.close()
json.dump(report, open(f"{OUT}/summary.json", "w"), indent=1, default=float)
print(json.dumps(report, indent=1, default=float))
