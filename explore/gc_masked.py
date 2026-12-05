"""CMB-style: mask known contamination, apodize, rerun pole space.
Mask: |b|<15, within 20 deg of the Galactic centre, LMC (10 deg), SMC (6 deg), auto-detected compact concentrations
(density > 5 robust sigma above the 5-deg local median; 1.5 deg holes). Cosine apodization over 2 deg.
Multipole weighting: smooth sin^2 ramp from l=16 to l=48 (instead of a sharp cut at 32). Nulls: phase-randomized full-sky,
then the same apodized mask. Run from repo root: python explore/gc_masked.py -> results/greatcircle/masked_*"""
import os, sys
sys.path.insert(0, os.getcwd())
src = open("explore/gc_real.py").read().split("rng = np.random.default_rng(5)")[0]
src = src.replace("sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))", "")
exec(src)
from scipy.spatial import cKDTree as KD
# --- smooth multipole ramp
ell = np.arange(S.lmax + 1); ramp = np.clip((ell - 16) / 32, 0, 1); ramp = np.sin(0.5 * np.pi * ramp)**2
Kt = kernel(S.lmax, 90, SIG) * ramp
# --- mask
treeG = KD(Vg)
def within(l0, b0, r):
    c = g.ang2vec(np.deg2rad(90 - b0), np.deg2rad(l0)); return Vg @ c > np.cos(np.deg2rad(r))
dens = MAPS["star density (counts)"]; dens = np.where(np.isfinite(dens), dens, np.nanmedian(dens))
_, nb5 = treeG.query(Vg, k=40)                                   # ~5 deg neighbourhood at nside 64
loc = np.log10(dens) - np.median(np.log10(dens)[nb5], axis=1)
rs = 1.4826 * np.median(np.abs(loc - np.median(loc)))
compact = loc > 5 * rs
mask = (np.abs(GB) < 15) | within(0, 0, 20) | within(280.5, -32.9, 10) | within(302.8, -44.3, 6)
if compact.any():
    cv = Vg[compact & ~mask]; d, _ = KD(cv).query(Vg) if len(cv) else (np.full(S.npix, 9), None)
    mask |= (d < np.deg2rad(1.5)) if len(cv) else False
ncomp = int((compact & ~((np.abs(GB) < 15) | within(0, 0, 20) | within(280.5, -32.9, 10) | within(302.8, -44.3, 6))).sum())
# apodize: weight = sin^2 ramp over 2 deg from the mask edge
dist, _ = KD(Vg[mask]).query(Vg); dist = np.rad2deg(dist)
W = np.where(mask, 0.0, np.sin(0.5 * np.pi * np.clip(dist / 2.0, 0, 1))**2)
fsky = float(W.mean()); print(f"mask: {ncomp} compact-source pixels added; effective sky fraction {fsky:.2f}")

rng = np.random.default_rng(5); summ, peaks = [], []
fig, axs = plt.subplots(len(MAPS), 2, figsize=(16, 3.9 * len(MAPS)), dpi=90); fig.patch.set_facecolor("#07090f")
for r, (name, mp) in enumerate(MAPS.items()):
    f = np.where(np.isfinite(mp), mp, np.nanmedian(mp)); mu_w = np.sum(W * f) / W.sum(); fw = W * (f - mu_w)
    a = S.alm(fw); h = S.synth(Kt[:, None] * a)
    hn = np.array([S.synth(Kt[:, None] * S.alm(W * S.synth(phase_rand(a, rng)))) for _ in range(NNULL)])
    z = (h - hn.mean(0)) / (hn.std(0) + 1e-12)
    sc = top20(z); loo = [top20((hn[i] - np.delete(hn, i, 0).mean(0)) / (np.delete(hn, i, 0).std(0) + 1e-12)) for i in range(NNULL)]
    sig = (sc - np.mean(loo)) / np.std(loo)
    ismax = np.all(z[:, None] >= z[NB], axis=1); pk = np.where(ismax & (GB >= 0))[0]; pk = pk[np.argsort(-z[pk])][:8]
    for k in pk: peaks.append(dict(map=name, z=round(z[k], 1), pole_l=round(GL[k], 1), pole_b=round(GB[k], 1), ecl_lat=round(EB[k], 1)))
    hi = z > 3; summ.append(dict(map=name, calibrated_top20_sig=round(sig, 1), max_z=round(z.max(), 1),
                                 frac_hot_in_spin_zone=round(float(np.mean(np.abs(EB[hi]) < 45)), 2) if hi.any() else np.nan))
    ax = axs[r, 0]; im = img(np.where(W > 0, f, np.nan)); lo, hi_ = np.nanpercentile(im, [1, 99])
    ax.imshow(im, origin="lower", cmap="magma", vmin=lo, vmax=hi_); ax.set_title(f"DR3 {name} (masked)", color="w", fontsize=10); ax.axis("off")
    ax = axs[r, 1]; ax.imshow(img(z), origin="lower", cmap="RdBu_r", vmin=-8, vmax=8); ax.axis("off")
    for (l0, b0), lab in [((0, 90), "GNP"), ((ECL_POLE[0], ECL_POLE[1]), "NEP")]:
        px, py = moll_xy(np.array(l0, float), np.array(b0, float)); ax.plot(px, py, "k+", ms=12, mew=2); ax.text(px + 8, py, lab, fontsize=8)
    ax.set_title(f"pole space, masked + tapered: calibrated score {sig:.1f}, max z {z.max():.1f}", color="w", fontsize=10)
    print(summ[-1], flush=True)
plt.tight_layout(); plt.savefig(f"{OUT}/masked_dr3_poles.png", facecolor=fig.get_facecolor())
pd.DataFrame(summ).to_csv(f"{OUT}/masked_dr3_summary.csv", index=False); pd.DataFrame(peaks).to_csv(f"{OUT}/masked_dr3_peaks.csv", index=False)
np.save(f"{OUT}/mask_weight_l6.npy", W)
print(pd.DataFrame(peaks).groupby("map").head(4).to_string(index=False))
