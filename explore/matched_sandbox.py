"""Sandbox: periodic 3D Gaussian field (cubic torus, side L) sampled on a sphere of radius R -> real matched circles at
cos(alpha) = L/(2R) along +-x, +-y, +-z. Compare with a non-periodic field. Also a Poisson 'quasar' version."""
import os, sys; sys.path.insert(0, os.getcwd())
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.ndimage import map_coordinates
import gaia_sht as g
from gaia_sht.matched import scan
rng = np.random.default_rng(1); N = 64
def grf(N, slope=-2.0):
    k = np.fft.fftfreq(N)*N; KX, KY, KZ = np.meshgrid(k, k, k, indexing="ij"); kk = np.sqrt(KX**2+KY**2+KZ**2); kk[0, 0, 0] = 1
    P = kk**slope; P[0, 0, 0] = 0; F = (rng.normal(size=(N,)*3) + 1j*rng.normal(size=(N,)*3))*np.sqrt(P); return np.fft.ifftn(F).real
from scipy.ndimage import gaussian_filter
box = gaussian_filter(grf(N), 2, mode='wrap'); box /= box.std()   # ~2 deg correlation on the sphere, like a level-5 map
L, R = 1.0, 0.8                       # torus side and sphere radius -> alpha = arccos(L/2R) = 51.3 deg
def periodic(v): x = (R*v/L*N) % N; return map_coordinates(box, x.T, order=1, mode="grid-wrap")
big = gaussian_filter(grf(N), 2*R*N/(2.2*R)/(R*N/L)); big /= big.std()       # non-periodic: one box spanning the whole sphere
def nonper(v): x = (R*v/(2.2*R) + 0.5)*N; return map_coordinates(big, x.T, order=1, mode="nearest")
# Poisson version: points drawn from exp(field), counted in pixels then sampled (shot-noise copies too)
t, p = g.nest2ang(32, np.arange(12288)); V = g.ang2vec(t, p)
lam = 6*np.exp(0.5*periodic(V)); cnt = rng.poisson(lam).astype(float)
from scipy.spatial import cKDTree; tree = cKDTree(V)
def poiss(v): return cnt[tree.query(v)[1]]
tc, pc = g.nest2ang(32, np.arange(12288)); C = g.ang2vec(tc, pc); C = C[C[:, 2] >= 0]  # half-sky centres, nside 8
alphas = np.deg2rad(np.arange(20, 89, 2.5)); aexp = np.rad2deg(np.arccos(L/(2*R)))
fig, axs = plt.subplots(1, 3, figsize=(16, 4.3), dpi=110)
for ax, (nm, fn) in zip(axs, [("periodic torus (field)", periodic), ("non-periodic (field)", nonper), ("periodic torus, Poisson counts ~6/pixel", poiss)]):
    Sm = scan(fn, C, alphas, K=128); med = np.median(Sm, 0); mad = 1.4826*np.median(np.abs(Sm - med), 0); Zs = (Sm - med)/mad
    i, j = np.unravel_index(np.argmax(Zs), Zs.shape); Sm = Zs
    ax.plot(np.rad2deg(alphas), Zs.max(0), "o-", label="max z over centres")
    ax.axvline(aexp, color="r", ls=":", label=f"expected α = {aexp:.0f}°"); ax.set_xlabel("circle radius α [deg]"); ax.set_ylabel("z (S vs other centres, per radius)"); ax.set_title(nm, fontsize=10); ax.legend(fontsize=8)
    print(nm, "peak z", round(Sm.max(), 1), "at alpha", round(np.rad2deg(alphas[j])), "centre", np.round(C[i], 2))
plt.tight_layout(); os.makedirs("results/matched", exist_ok=True); plt.savefig("results/matched/sandbox.png")
