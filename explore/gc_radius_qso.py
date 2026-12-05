"""Radius-scanned pole space on quasar counts (Gaia-only DSC-joint G<20 |plx|<1sigma, and external agn_cross_id),
after regressing out red-clump reddening (+ squared) and the |b| profile. |b|>25 deg mask. -> results/greatcircle/radius_qso.*"""
import os, sys, json; sys.path.insert(0, os.getcwd())
src = open("explore/gc_radius_scan.py").read()
exec(src.split("rc = pd.read_csv")[0])
ALPHA = np.arange(8, 91, 3); NN = 24; KS = {a: kernel(64, a, 1.0)*ramp for a in ALPHA}
IW, IH = 600, 300; x_ = np.linspace(-2*np.sqrt(2), 2*np.sqrt(2), IW); y_ = np.linspace(np.sqrt(2), -np.sqrt(2), IH); X_, Y_ = np.meshgrid(x_, y_)
ins = X_**2/8 + Y_**2/2 <= 1; th_ = np.arcsin(np.clip(Y_/np.sqrt(2), -1, 1)); b_ = np.arcsin(np.clip((2*th_+np.sin(2*th_))/np.pi, -1, 1)); l_ = -np.pi*X_/(2*np.sqrt(2)*np.cos(th_)+1e-12); ins &= np.abs(l_) <= np.pi
LUT = cKDTree(Vg).query(np.stack([np.cos(b_)*np.cos(l_), np.cos(b_)*np.sin(l_), np.sin(b_)], -1)[ins])[1]
rc = pd.read_csv("data/dr3/15_redclump_l5.csv.gz"); s = rc[rc.dshell >= 15]
nE = np.bincount(s.hpx5.astype(int), weights=s.n, minlength=12288); E = np.bincount(s.hpx5.astype(int), weights=s.s_e, minlength=12288)
E = np.where(nE >= 3, E/np.maximum(nE, 1), np.nan); E = np.where(np.isnan(E), np.nanmedian(E), E)
up = lambda c4: np.repeat(c4, 4)/4.0                                     # nested level 4 -> 5
q = pd.read_csv("data/dr3/05c_qsocand_astro_l4.csv.gz"); qs = q[(q.lab_joint.astype(str).str.strip() == "quasar") & (q.gmag < 20) & (q.ptier < 1)]
x = pd.read_csv("data/dr3/04_qso_l4.csv.gz")
Wq = W*(np.abs(GB) > 25)
MAPS = {"Gaia-only quasars (DSC-joint, G<20)": up(np.bincount(qs.hpx4.astype(int), weights=qs.n, minlength=3072)),
        "external quasars (agn_cross_id)": up(np.bincount(x.hpx4.astype(int), weights=x.n, minlength=3072))}
out = {}; best = {}; rng = np.random.default_rng(5)
for nm, c in MAPS.items():
    m = Wq > 0; d = np.where(m, c/np.mean(c[m]) - 1, 0)
    T = np.c_[np.ones(m.sum()), E[m], E[m]**2]; coef, *_ = np.linalg.lstsq(T, d[m], rcond=None); d[m] -= T @ coef
    f, w = prep(np.where(m, d, np.nan), Wq); a = S.alm(f); nulls = [S.alm(aaft(a, f, w, rng)) for _ in range(NN)]; Z = []
    for al in ALPHA:
        k = KS[al]; hh = S.synth(k[:, None]*a); hn = np.array([S.synth(k[:, None]*b) for b in nulls]); Z.append((hh - hn.mean(0))/(hn.std(0) + 1e-12))
    Z = np.array(Z); i, j = np.unravel_index(np.argmax(Z), Z.shape)
    out[nm] = dict(max_z=round(float(Z.max()), 1), best_radius_deg=int(ALPHA[i]), best_centre_lb=[round(GL[j]), round(GB[j])],
                   per_radius_max_z={int(al): round(float(Z[k].max()), 1) for k, al in enumerate(ALPHA)}); best[nm] = (Z, i); print(nm, out[nm]["max_z"], out[nm]["best_radius_deg"], out[nm]["best_centre_lb"])
json.dump(out, open(f"{OUT}/radius_qso.json", "w"), indent=1)
fig, axs = plt.subplots(2, 2, figsize=(14, 7.5), dpi=100, gridspec_kw=dict(width_ratios=[1, 1.6]))
for r, nm in enumerate(MAPS):
    Z, i = best[nm]; axs[r, 0].plot(ALPHA, Z.max(1), "o-", label="data"); axs[r, 0].set_xlabel("circle radius α [deg]"); axs[r, 0].set_ylabel("max z over centres"); axs[r, 0].set_title(nm, fontsize=10)
    img = np.full((IH, IW), np.nan); img[ins] = Z[i][LUT]; axs[r, 1].imshow(img, cmap="RdBu_r", vmin=-6, vmax=6); axs[r, 1].axis("off"); axs[r, 1].set_title(f"centre map at best radius α = {ALPHA[i]}°", fontsize=9)
plt.tight_layout(); plt.savefig(f"{OUT}/radius_qso.png")
