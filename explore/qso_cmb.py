"""CMB-style analysis of the DR3 external-catalogue quasar counts (agn_cross_id, HEALPix level 4).
delta = n / nbar - 1 on |b| > 30 deg (Magellanic Clouds masked); pseudo-C_l / f_sky minus Poisson shot noise;
dipole (with and without an ecliptic-latitude systematics template); quadrupole/octupole preferred axes and their
alignment; even/odd parity ratio; low-l power. Reference: 200 isotropic Poisson skies through the same mask.
Run from repo root: python explore/qso_cmb.py -> results/quasar_cmb/"""
import os, sys, json
sys.path.insert(0, os.getcwd())
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import gaia_sht as g
from gaia_sht.sht import SHT
from scipy.special import sph_harm_y
OUT = "results/quasar_cmb"; os.makedirs(OUT, exist_ok=True)
NS = 16; S = SHT(NS, 32); LMAX = 32
V = g.ang2vec(S.th, S.ph); Vg = V @ g.R_ICRS2GAL.T; gt, gp = g.vec2ang(Vg); GB = 90 - np.rad2deg(gt)
Ve = V @ g.R_ICRS2ECL.T; EB = 90 - np.rad2deg(np.arccos(np.clip(Ve[:, 2], -1, 1)))
def lb2v(l, b): return g.ang2vec(np.deg2rad(90 - b), np.deg2rad(l))
mask = (np.abs(GB) > 30) & (Vg @ lb2v(280.5, -32.9) < np.cos(np.deg2rad(12))) & (Vg @ lb2v(302.8, -44.3) < np.cos(np.deg2rad(8)))
q = pd.read_csv("data/dr3/04_qso_l4.csv.gz"); n = np.zeros(S.npix); n[q.hpx4.astype(int).values] = q.n.values
fsky = mask.mean(); nbar = n[mask].mean(); Npix_sr = S.npix / (4 * np.pi); nbar_sr = nbar * Npix_sr
def cl_of(a):
    p = np.abs(a)**2; return (p[:, 0] + 2 * p[:, 1:].sum(1)) / (2 * np.arange(a.shape[0]) + 1)
def spectrum(cnt):
    d = np.where(mask, cnt / cnt[mask].mean() - 1, 0.0); return cl_of(S.alm(d)) / fsky - 1 / (cnt[mask].mean() * Npix_sr), d
def dipole(cnt, eclip=False):
    d = cnt[mask] / cnt[mask].mean() - 1; X = np.c_[np.ones(mask.sum()), V[mask] @ g.R_ICRS2GAL.T]
    if eclip: X = np.c_[X, np.abs(EB[mask]), EB[mask]**2]
    c, *_ = np.linalg.lstsq(X, d, rcond=None); dv = c[1:4]; A = np.linalg.norm(dv); tt, pp = g.vec2ang(dv / A)
    return A, (np.rad2deg(pp) % 360, 90 - np.rad2deg(tt))
def axis(d, l):
    """Preferred axis of multipole l: direction maximizing sum_m m^2 |a_lm|^2 with z along that direction."""
    best, bestv = -1, None; P = V[mask]; dm = d[mask]
    for th in np.deg2rad(np.arange(0, 91, 4)):
        for ph in np.deg2rad(np.arange(0, 360, 4)):
            z = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
            h = np.array([1., 0, 0]) if abs(z[0]) < 0.9 else np.array([0, 1., 0])
            e1 = np.cross(z, h); e1 /= np.linalg.norm(e1); e2 = np.cross(z, e1)
            tl = np.arccos(np.clip(P @ z, -1, 1)); az = np.arctan2(P @ e2, P @ e1); val = 0
            for m in range(1, l + 1):
                am = np.sum(dm * np.conj(sph_harm_y(l, m, tl, az))); val += m * m * abs(am)**2
            if val > best: best, bestv = val, z
    return bestv
def parity(c, l0=2, l1=20):
    ell = np.arange(c.size); ev = (ell >= l0) & (ell <= l1) & (ell % 2 == 0); od = (ell >= l0) & (ell <= l1) & (ell % 2 == 1)
    return float(np.mean(ell[ev] * (ell[ev] + 1) * c[ev]) / np.mean(ell[od] * (ell[od] + 1) * c[od]))

c_obs, d_obs = spectrum(n)
A0, dir0 = dipole(n); A1, dir1 = dipole(n, eclip=True)
ax2, ax3 = axis(d_obs, 2), axis(d_obs, 3); ang23 = np.rad2deg(np.arccos(abs(ax2 @ ax3)))
R_obs = parity(c_obs)
rng = np.random.default_rng(42); NS_ = 200; sims_c, sims_A, sims_R, sims_ang = [], [], [], []
lam = np.where(mask, nbar, nbar)
for i in range(NS_):
    s = rng.poisson(lam).astype(float); c, d = spectrum(s); sims_c.append(c); sims_A.append(dipole(s)[0]); sims_R.append(parity(c))
    if i < 40:
        a2, a3 = axis(d, 2), axis(d, 3); sims_ang.append(np.rad2deg(np.arccos(abs(a2 @ a3))))
sims_c = np.array(sims_c)
beta = 369.82 / 299792.458; x, alpha = 1.0, 0.75; D_kin = (2 + x * (1 + alpha)) * beta
cmb_dir = (264.0, 48.3)
def sep(a, b):
    return float(np.rad2deg(np.arccos(np.clip(lb2v(*a) @ lb2v(*b), -1, 1))))
res = dict(n_quasars_in_mask=int(n[mask].sum()), fsky=round(float(fsky), 3), nbar_per_pixel=round(float(nbar), 1),
           dipole=dict(amplitude=round(float(A0), 4), direction_lb=[round(float(dir0[0]), 1), round(float(dir0[1]), 1)],
                       amplitude_with_ecliptic_template=round(float(A1), 4), direction_with_template=[round(float(dir1[0]), 1), round(float(dir1[1]), 1)],
                       poisson_noise_amplitude_95pct=round(float(np.percentile(sims_A, 95)), 4), expected_kinematic=round(float(D_kin), 4),
                       angle_to_cmb_dipole_deg=round(sep(dir0, cmb_dir), 1), angle_to_cmb_with_template=round(sep(dir1, cmb_dir), 1)),
           quadrupole_octupole_angle_deg=round(float(ang23), 1),
           q_o_angle_random_fraction_smaller=round(float(np.mean(np.array(sims_ang) <= ang23)), 2),
           parity_ratio_even_over_odd=round(R_obs, 2), parity_ratio_sims_mean_sd=[round(float(np.mean(sims_R)), 2), round(float(np.std(sims_R)), 2)],
           lowl_power_vs_poisson_z={str(l): round(float((c_obs[l] - sims_c[:, l].mean()) / sims_c[:, l].std()), 1) for l in range(1, 9)})
json.dump(res, open(f"{OUT}/summary.json", "w"), indent=1); print(json.dumps(res, indent=1))
ell = np.arange(LMAX + 1)
fig, axs = plt.subplots(1, 2, figsize=(14, 4.6), dpi=110)
ax = axs[0]; lo, hi = np.percentile(sims_c, [2.5, 97.5], axis=0)
ax.fill_between(ell[1:], (ell * (ell + 1) * lo / (2 * np.pi))[1:], (ell * (ell + 1) * hi / (2 * np.pi))[1:], color="#8ecae6", alpha=.5, label="isotropic Poisson skies (95%)")
ax.plot(ell[1:], (ell * (ell + 1) * c_obs / (2 * np.pi))[1:], "o-", color="#fb8500", label="DR3 external quasars")
ax.axhline(0, color="k", lw=.5); ax.set_xlabel(r"$\ell$"); ax.set_ylabel(r"$\ell(\ell+1)C_\ell/2\pi$ (shot noise removed)")
ax.set_title("Quasar number-count power spectrum, |b| > 30°"); ax.legend(fontsize=8)
ax = axs[1]; ax.hist(sims_A, bins=30, color="#8ecae6", label="isotropic Poisson skies")
ax.axvline(A0, color="#fb8500", lw=2, label=f"observed dipole {A0:.3f}"); ax.axvline(A1, color="#fb8500", ls="--", label=f"with ecliptic template {A1:.3f}")
ax.axvline(D_kin, color="k", ls=":", label=f"expected kinematic {D_kin:.4f}"); ax.set_xlabel("dipole amplitude"); ax.legend(fontsize=8)
ax.set_title("Number-count dipole")
plt.tight_layout(); plt.savefig(f"{OUT}/qso_cmb.png")
