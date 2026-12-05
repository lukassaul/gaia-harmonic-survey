"""Small-circle (radius-scanned) pole-space transform: Hough space over pole x radius alpha, AAFT-calibrated per radius.
Maps: red-clump reddening (< 1 kpc and 1-2.5 kpc), reddened-star box counts, M dwarfs (null). -> results/greatcircle/radius_scan.*"""
import os, sys, json; sys.path.insert(0, os.getcwd())
exec(open("explore/gc_battery.py").read().split('d = np.load("results/battery/maps_scalar.npz"')[0])
Vg = V @ g.R_ICRS2GAL.T; gt, gp = g.vec2ang(Vg); GL, GB = np.rad2deg(gp) % 360, 90 - np.rad2deg(gt); bb = np.minimum((np.abs(GB)//2).astype(int), 44)
def prep(f, w=W):
    ok = np.isfinite(f); w = w*ok; f = np.where(ok, f, 0)
    prof = np.bincount(bb, weights=f*(w > 0), minlength=45)/np.maximum(np.bincount(bb, weights=(w > 0).astype(float), minlength=45), 1)
    f = f - prof[bb]; return w*(f - np.sum(w*f)/w.sum()), w
rc = pd.read_csv("data/dr3/15_redclump_l5.csv.gz")
def rcE(s0, s1):
    s = rc[(rc.dshell >= s0) & (rc.dshell < s1)]; n = np.bincount(s.hpx5.astype(int), weights=s.n, minlength=12288); e = np.bincount(s.hpx5.astype(int), weights=s.s_e, minlength=12288)
    return np.where(n >= 3, e/np.maximum(n, 1), np.nan)
h = pd.read_csv("data/dr3/16_hrd_sky_l5.csv.gz").dropna(); h[["cbin", "mbin", "hpx5"]] = h[["cbin", "mbin", "hpx5"]].astype(int)
sel = lambda m: np.log1p(np.bincount(h.hpx5[m], weights=h.n[m], minlength=12288))
MAPS = {"red-clump E(BP-RP), < 1 kpc": rcE(10, 15), "red-clump E(BP-RP), 1-2.5 kpc": rcE(15, 17),
        "reddened stars (BP-RP 1.75-2.75, M_G 0-6)": sel((h.cbin >= 7) & (h.cbin <= 10) & (h.mbin >= 0) & (h.mbin <= 5)),
        "M dwarfs (null)": sel((h.cbin >= 8) & (h.mbin >= 9))}
ALPHA = np.arange(8, 91, 3); rng = np.random.default_rng(3); NN = 24; out = {}; best = {}
KS = {a: kernel(64, a, 1.0)*ramp for a in ALPHA}
for nm, f0 in MAPS.items():
    f, w = prep(f0); a = S.alm(f); nulls = [S.alm(aaft(a, f, w, rng)) for _ in range(NN)]; Z = []
    for al in ALPHA:
        k = KS[al]; hh = S.synth(k[:, None]*a); hn = np.array([S.synth(k[:, None]*b) for b in nulls]); Z.append((hh - hn.mean(0))/(hn.std(0) + 1e-12))
    Z = np.array(Z); i, j = np.unravel_index(np.argmax(Z), Z.shape)
    out[nm] = dict(max_z=round(float(Z.max()), 1), best_radius_deg=int(ALPHA[i]), best_centre_lb=[round(GL[j]), round(GB[j])],
                   per_radius_max_z={int(al): round(float(Z[k].max()), 1) for k, al in enumerate(ALPHA)}); best[nm] = (Z, i); print(nm, out[nm]["max_z"], out[nm]["best_radius_deg"], out[nm]["best_centre_lb"])
json.dump(out, open(f"{OUT}/radius_scan.json", "w"), indent=1)
IW, IH = 600, 300; x = np.linspace(-2*np.sqrt(2), 2*np.sqrt(2), IW); y = np.linspace(np.sqrt(2), -np.sqrt(2), IH); X, Y = np.meshgrid(x, y)
ins = X**2/8 + Y**2/2 <= 1; th = np.arcsin(np.clip(Y/np.sqrt(2), -1, 1)); b_ = np.arcsin(np.clip((2*th+np.sin(2*th))/np.pi, -1, 1)); l_ = -np.pi*X/(2*np.sqrt(2)*np.cos(th)+1e-12); ins &= np.abs(l_) <= np.pi
LUT = cKDTree(Vg).query(np.stack([np.cos(b_)*np.cos(l_), np.cos(b_)*np.sin(l_), np.sin(b_)], -1)[ins])[1]
fig, axs = plt.subplots(len(MAPS), 2, figsize=(14, 3.6*len(MAPS)), dpi=100, gridspec_kw=dict(width_ratios=[1, 1.6]))
for r, nm in enumerate(MAPS):
    Z, i = best[nm]; axs[r, 0].plot(ALPHA, Z.max(1), "o-"); axs[r, 0].set_xlabel("circle radius α [deg]"); axs[r, 0].set_ylabel("max z over poles"); axs[r, 0].set_title(nm, fontsize=10)
    axs[r, 0].axvline(58, color="r", ls=":", lw=.8); img = np.full((IH, IW), np.nan); img[ins] = Z[i][LUT]
    axs[r, 1].imshow(img, cmap="RdBu_r", vmin=-6, vmax=6); axs[r, 1].axis("off"); axs[r, 1].set_title(f"centre map at best radius α = {ALPHA[i]}° (Galactic, l=0 centre)", fontsize=9)
plt.tight_layout(); plt.savefig(f"{OUT}/radius_scan.png")
