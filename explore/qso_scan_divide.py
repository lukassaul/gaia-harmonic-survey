"""Divide quasar counts by Gaia scanning exposure (mean matched transits per source, G<19), then redo C_l + dipole."""
import os, sys; sys.path.insert(0, os.getcwd())
exec(open("explore/qso_cmb.py").read().split("c_obs, d_obs = spectrum(n)")[0])
cmb_dir = (264.0, 48.3)
def sep(a, b): return float(np.rad2deg(np.arccos(np.clip(lb2v(*a) @ lb2v(*b), -1, 1))))
sc = pd.read_csv("data/dr3/06_scan_geometry_l6.csv.gz"); i4 = sc.hpx6.values.astype(np.int64) // 16
T = np.bincount(i4, weights=sc.s_mt.values, minlength=int(S.npix)) / np.bincount(i4, weights=sc.n.values.astype(float), minlength=int(S.npix))   # mean transits per source, level 4
lT = np.log(T[mask]); ln = np.log(n[mask]); gam = np.polyfit(lT, ln, 1)[0]
print(f"transits/source: {T[mask].min():.1f}..{T[mask].max():.1f}; fitted n ∝ T^{gam:.2f}; corr(log n, log T) = {np.corrcoef(lT, ln)[0,1]:.2f}")
ell = np.arange(LMAX + 1); out = {}
for lab, w in [("raw", np.ones(S.npix)), ("n/T", 1 / T), (f"n/T^{gam:.2f}", T**-gam)]:
    c, _ = spectrum(n * w); A, dr = dipole(n * w)
    D = ell * (ell + 1) * c / (2 * np.pi); out[lab] = D
    ev = D[2:21][::2].mean(); od = D[3:21][::2].mean()
    print(f"{lab:10s} dipole {A:.4f} -> (l,b)=({dr[0]:.0f},{dr[1]:.0f})  ang to CMB {sep(dr, cmb_dir):.0f}°  even/odd l(l+1)Cl (2-20) = {ev:.4f}/{od:.4f} = {ev/od:.1f}")
fig, ax = plt.subplots(1, 2, figsize=(14, 4.6), dpi=110)
for lab, D in out.items(): ax[0].plot(ell[1:], D[1:], "o-", ms=3, label=lab)
ax[0].set_xlabel(r"$\ell$"); ax[0].set_ylabel(r"$\ell(\ell+1)C_\ell/2\pi$"); ax[0].legend(); ax[0].set_title("Quasar counts divided by scanning exposure")
ax[1].scatter(T[mask], n[mask], s=4, alpha=.5); ax[1].set_xlabel("mean matched transits per source"); ax[1].set_ylabel("quasars / pixel"); ax[1].set_xscale("log"); ax[1].set_yscale("log")
plt.tight_layout(); plt.savefig("results/quasar_cmb/qso_scan_divide.png")
