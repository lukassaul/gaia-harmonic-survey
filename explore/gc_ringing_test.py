"""Are the evenly spaced spots in the density pole map real structure or filter ringing / interference?
Fake sky with only known features (Galactic plane band, bulge windows, LMC, SMC), same pipeline as gc_real.py.
Run from repo root: python explore/gc_ringing_test.py -> results/greatcircle/ringing_test.png"""
import os, sys
sys.path.insert(0, os.getcwd())
src = open("explore/gc_real.py").read().split("rng = np.random.default_rng(5)")[0]
src = src.replace("sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))", "")
exec(src)
rng = np.random.default_rng(5)
def pole_z(f, n=30):
    f = f - f.mean(); a = S.alm(f); h = S.synth(K[:, None] * a)
    hn = np.array([S.synth(K[:, None] * phase_rand(a, rng)) for _ in range(n)]); return (h - hn.mean(0)) / (hn.std(0) + 1e-12), h
real = MAPS["star density (counts)"]; real = np.where(np.isfinite(real), real, np.nanmedian(real))
def blob(l0, b0, s):
    c = g.ang2vec(np.deg2rad(90 - b0), np.deg2rad(l0)); ang = np.arccos(np.clip(Vg @ c, -1, 1)); return np.exp(-0.5 * (ang / np.deg2rad(s))**2)
lat = GB
fake = (np.exp(-np.abs(lat) / 6.0) * 1.0 + 3.0 * blob(1.5, -4.0, 2.5) + 2.0 * blob(2.0, 4.5, 2.0) + 2.5 * blob(280.5, -32.9, 2.5)
        + 1.0 * blob(302.8, -44.3, 1.2))
fake *= np.nanpercentile(real, 99) / fake.max()
z_real, h_real = pole_z(real); z_fake, h_fake = pole_z(fake)
r = np.corrcoef(h_real, h_fake)[0, 1]; rz = np.corrcoef(z_real, z_fake)[0, 1]
print(f"correlation of pole maps, real vs fake (known features only): raw r = {r:.2f}, z-maps r = {rz:.2f}")
# a single point source: what does one compact source look like in pole space?
z_pt, _ = pole_z(blob(0.0, 0.0, 0.5) * 1000)
fig, axs = plt.subplots(1, 3, figsize=(21, 4.4), dpi=95); fig.patch.set_facecolor("#07090f")
for ax, zz, t in zip(axs, [z_real, z_fake, z_pt], ["REAL density: pole space", "FAKE sky (plane + bulge windows + LMC + SMC only): pole space",
                                                  "ONE point source at the Galactic centre: pole space"]):
    ax.imshow(img(zz), origin="lower", cmap="RdBu_r", vmin=-8, vmax=8); ax.axis("off"); ax.set_title(t, color="w", fontsize=10)
plt.tight_layout(); plt.savefig(f"{OUT}/ringing_test.png", facecolor=fig.get_facecolor())
# fringe spacing expected from the band-pass: dominant multipole of the kernel
w = np.abs(K); leff = float((np.arange(K.size) * w).sum() / w.sum())
print(f"kernel-weighted mean multipole = {leff:.0f}  -> fringe half-period ~ {180/leff:.1f} deg")
