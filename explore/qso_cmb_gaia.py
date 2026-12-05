"""CMB-style dipole / C_l on the Gaia-only (BP/RP spectrum-selected) quasar sample, data/dr3/05_specqso_q*.csv.gz.
Scans purity (ptier) and magnitude-limit cuts; same mask and estimators as qso_cmb.py. Output results/quasar_cmb/gaia_only.*"""
import os, sys, glob, json; sys.path.insert(0, os.getcwd())
exec(open("explore/qso_cmb.py").read().split("c_obs, d_obs = spectrum(n)")[0])
cmb_dir = (264.0, 48.3)
def sep(a, b): return float(np.rad2deg(np.arccos(np.clip(lb2v(*a) @ lb2v(*b), -1, 1))))
fs = sorted(glob.glob("data/dr3/05_specqso_q*.csv.gz"))
if fs: q = pd.concat([pd.read_csv(f) for f in fs])
else:  # light version: 05b_qsocand_l4 -> ptier 5 = DSC quasar, 9 = DSC-joint quasar
    q = pd.read_csv("data/dr3/05b_qsocand_l4.csv.gz"); q["ptier"] = np.where(q.lab_joint.astype(str).str.strip() == "quasar", 9, 5)
ell = np.arange(LMAX + 1); rows = []; fig, ax = plt.subplots(figsize=(8, 4.6), dpi=110)
for pmin in (5, 8, 9):
    for gmax in (19, 20, 21):
        s = q[(q.ptier >= pmin) & (q.gmag < gmax)]; cnt = np.bincount(s.hpx4.astype(int), weights=s.n, minlength=int(S.npix))
        if cnt[mask].mean() < 20: continue
        c, _ = spectrum(cnt); A, dr = dipole(cnt); A2, dr2 = dipole(cnt, eclip=True); D = ell * (ell + 1) * c / (2 * np.pi)
        noise95 = 2.45 * np.sqrt(3 / (cnt[mask].sum()))  # ~95% isotropic-Poisson dipole amplitude (Rayleigh, 3 components)
        r = dict(P_min=pmin / 10, G_max=gmax, N=int(cnt[mask].sum()), dipole=round(A, 4), dir_lb=[round(dr[0]), round(dr[1])],
                 dipole_ecl=round(A2, 4), dir_ecl=[round(dr2[0]), round(dr2[1])], noise95=round(noise95, 4),
                 ang_cmb=round(sep(dr, cmb_dir)), ang_ncp=round(sep(dr, (122.9, 27.1))),
                 even_odd=round(float(D[2:21][::2].mean() / D[3:21][::2].mean()), 2))
        rows.append(r); print(r)
        if gmax == 20: ax.plot(ell[1:], D[1:], "o-", ms=3, label=f"P≥{pmin/10}, G<{gmax}")
ax.axhline(0, color="k", lw=.5); ax.set_xlabel(r"$\ell$"); ax.set_ylabel(r"$\ell(\ell+1)C_\ell/2\pi$ (shot noise removed)")
ax.set_title("Gaia-only quasars (BP/RP-selected), |b|>30°"); ax.legend(); plt.tight_layout(); plt.savefig("results/quasar_cmb/gaia_only.png")
json.dump(dict(expected_kinematic=0.0046, cuts=rows), open("results/quasar_cmb/gaia_only.json", "w"), indent=1)
