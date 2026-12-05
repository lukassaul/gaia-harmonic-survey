"""Circle transform on sandbox skies.
 1. Check: harmonic great-circle transform vs brute-force band counting (3-torus sky).
 2. Multi-width great-circle significance maps for the 3-torus.
 3. Small circles: sandbox 'matched circles' universe (field sources in a thin shell), scan radius alpha and recover
    the predicted circle radius arccos(L / 2r).
Run from repo root: python explore/circle_transform_sandbox.py -> results/greatcircle/transform_*.png
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
src = open(os.path.join(os.path.dirname(__file__), "greatcircle_sandbox.py")).read().split("MODELS = [")[0]
exec(src)                                     # galaxy model, copies(), observe(), hough(), img(), TREE, VPIX ...
from gaia_sht.circles import CircleTransform
CT = CircleTransform(32, 64)

# ---------------------------------------------------------------- 1. check against brute force
cps = copies("torus", 120); w = np.log1p(observe(cps))
F = CT.per_l_maps(CT.alm(w))
h_harm = CT.transform(F, 90, 1.5); h_brute = hough(w)
r = np.corrcoef(h_harm, h_brute)[0, 1]
print(f"harmonic vs brute-force great-circle transform: r = {r:.3f}")

# ---------------------------------------------------------------- 2. multi-width significance (nulls through the same transform)
NN = 12
nullF = [CT.per_l_maps(CT.alm(np.log1p(observe(cps, scramble=np.random.default_rng(1000 + i))))) for i in range(NN)]
widths = [1.5, 3, 6, 12]
fig, axs = plt.subplots(1, len(widths), figsize=(22, 3.6), dpi=95); fig.patch.set_facecolor("#07090f")
for ax, s in zip(axs, widths):
    K = CT.kernel(90, s); h = K @ F; hn = np.array([K @ G for G in nullF])
    z = (h - hn.mean(0)) / (hn.std(0) + 1e-9)
    ax.imshow(img(z), origin="lower", cmap="RdBu_r", vmin=-6, vmax=6); ax.axis("off")
    ax.set_title(f"great circles, width σ = {s}°  (max z {z.max():.1f})", color="w", fontsize=10)
    print(f"width {s:4.1f} deg: max z {z.max():.1f}")
plt.tight_layout(); plt.savefig(f"{OUT}/transform_widths.png", facecolor=fig.get_facecolor())

# ---------------------------------------------------------------- 3. small circles: matched-circle universe
L = 120.0; rmin, rmax = 185.0, 195.0; rs = 0.5 * (rmin + rmax)
rf = np.random.default_rng(7); NF = 3000; FU = rf.random((NF, 3)) - 0.5        # field sources, fractional cell coords
def field_sky(scramble=None):
    cnt = np.zeros(NPIX); n = int(np.ceil((rmax + L) / L))
    for i in range(-n, n + 1):
        for j in range(-n, n + 1):
            for k in range(-n, n + 1):
                X = (FU + [i, j, k]) * L - SUN
                if scramble is not None:          # null: each copy of the cell gets its own random rotation about the Sun
                    q = scramble.normal(size=(3, 3)); Q, _ = np.linalg.qr(q); X = X @ Q.T
                d = np.linalg.norm(X, axis=1); ok = (d >= rmin) & (d <= rmax)
                if ok.any():
                    _, pix = TREE.query(X[ok] / d[ok, None]); np.add.at(cnt, pix, 1)
    return cnt
w2 = field_sky(); F2 = CT.per_l_maps(CT.alm(w2 - w2.mean()))
nF2 = [CT.per_l_maps(CT.alm((lambda c: c - c.mean())(field_sky(np.random.default_rng(500 + i))))) for i in range(8)]
alphas = np.arange(20, 91, 2.5); zmax = []
a_pred = np.rad2deg(np.arccos(L / (2 * rs)))
for a in alphas:
    K = CT.kernel(a, 1.5); h = K @ F2; hn = np.array([K @ G for G in nF2])
    zmax.append(((h - hn.mean(0)) / (hn.std(0) + 1e-9)).max())
best = alphas[int(np.argmax(zmax))]
print(f"predicted matched-circle radius {a_pred:.1f} deg; strongest radius found {best:.1f} deg")
K = CT.kernel(best, 1.5); h = K @ F2; hn = np.array([K @ G for G in nF2]); zb = (h - hn.mean(0)) / (hn.std(0) + 1e-9)
fig = plt.figure(figsize=(20, 4.6), dpi=95); fig.patch.set_facecolor("#07090f")
a0 = fig.add_axes([0.01, 0.08, 0.32, 0.84]); a0.imshow(img(w2), origin="lower", cmap="inferno"); a0.axis("off")
a0.set_title(f"field sources in a {rmin:.0f}–{rmax:.0f} kpc shell, 3-torus L = {L:.0f} kpc", color="w", fontsize=10)
a1 = fig.add_axes([0.38, 0.16, 0.25, 0.7]); a1.set_facecolor("#07090f")
a1.plot(alphas, zmax, "o-", color="#ffb547"); a1.axvline(a_pred, color="#7dd3fc", ls="--")
a1.text(a_pred + 1, max(zmax) * 0.95, f"predicted {a_pred:.1f}°", color="#7dd3fc")
a1.set_xlabel("circle radius α [deg]", color="w"); a1.set_ylabel("strongest pole significance (z)", color="w"); a1.tick_params(colors="w")
a1.set_title("scanning the circle radius", color="w", fontsize=10)
a2 = fig.add_axes([0.66, 0.08, 0.33, 0.84]); a2.imshow(img(zb), origin="lower", cmap="RdBu_r", vmin=-6, vmax=6); a2.axis("off")
a2.set_title(f"pole space at α = {best:.1f}°: centres of the matched circles", color="w", fontsize=10)
plt.savefig(f"{OUT}/transform_small_circles.png", facecolor=fig.get_facecolor())
