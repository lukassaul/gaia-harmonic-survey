"""Great-circle (spherical Hough) detector on sandbox skies.

Each sky: copies of a toy Milky Way placed by a periodic lattice (same model as docs/periodic.html), observed from the
Sun with G<21, dust, and a 400 kpc range. Our own Galaxy is left out so the detector sees only the copies.
Pole-space map: h(n) = sum over sky pixels of w(x) for |n.x| < sin(delta)  (w = log(1+counts)).
Significance: z(n) = (h - mean_null) / std_null, nulls = same copies (same distances, same brightness) placed in random
directions, which destroys alignments but keeps everything else.
Run from repo root: python explore/greatcircle_sandbox.py -> results/greatcircle/sandbox.png
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
import gaia_sht as g

OUT = "results/greatcircle"; os.makedirs(OUT, exist_ok=True)
NS = 32; NPIX = 12 * NS**2
TH, PH = g.nest2ang(NS, np.arange(NPIX)); VPIX = g.ang2vec(TH, PH) @ g.R_ICRS2GAL.T   # pixel centres, Galactic xyz
TREE = cKDTree(VPIX)
SUN = np.array([-8.2, 0, 0.02]); rng0 = np.random.default_rng(2026)

# ---------------------------------------------------------------- toy Milky Way (as in the sandbox)
def lbd(l, b, d):
    l, b = np.deg2rad(l), np.deg2rad(b); return SUN + d * np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])
def galaxy(N=25000, seed=2026):
    r = np.random.default_rng(seed); c = r.random(N); P = np.zeros((N, 3))
    def disc(m, h, hz):
        n = m.sum(); R = -h * np.log(r.random(n) * r.random(n) + 1e-12); f = 2 * np.pi * r.random(n)
        P[m] = np.c_[R * np.cos(f), R * np.sin(f), r.laplace(0, hz, n)]
    disc(c < .62, 2.6, .3); disc((c >= .62) & (c < .74), 2.0, .9)
    m = (c >= .74) & (c < .92); n = m.sum(); a, b2 = r.normal(0, 1, n), r.normal(0, .45, n); br = np.deg2rad(27)
    P[m] = np.c_[a * np.cos(br) - b2 * np.sin(br), a * np.sin(br) + b2 * np.cos(br), r.normal(0, .4, n)]
    m = (c >= .92) & (c < .94); n = m.sum(); lo, hi = 1.0, 60**-.5; rr = (lo - r.random(n) * (lo - hi))**-2
    u = r.normal(size=(n, 3)); P[m] = rr[:, None] * u / np.linalg.norm(u, axis=1)[:, None]
    m = (c >= .94) & (c < .98); P[m] = lbd(280.5, -32.9, 50) + r.normal(0, 1, (m.sum(), 3)) * [1.5, 1.5, .6]
    m = c >= .98; P[m] = lbd(302.8, -44.3, 62) + r.normal(0, .8, (m.sum(), 3))
    k = .15 * np.log(10); M = np.log(np.exp(-4 * k) + r.random(N) * (np.exp(13 * k) - np.exp(-4 * k))) / k
    o = np.argsort(M); return P[o], M[o]
GP, GM = galaxy()

def rotm(a, b):
    ca, sa, cb, sb = np.cos(a), np.sin(a), np.cos(b), np.sin(b)
    return np.array([[ca, -sa * cb, sa * sb], [sa, ca * cb, -ca * sb], [0, sb, cb]])
def axrot(u, t):
    c, s, C = np.cos(t), np.sin(t), 1 - np.cos(t); x, y, z = u
    return np.array([[c + x * x * C, x * y * C - z * s, x * z * C + y * s], [y * x * C + z * s, c + y * y * C, y * z * C - x * s],
                     [z * x * C - y * s, z * y * C + x * s, c + z * z * C]])

def copies(mode, L, twist=0, rotA=0, rotB=0, asp=1, dmax=400):
    """List of (rotation matrix or None, translation) for every copy except our own Galaxy."""
    R = rotm(np.deg2rad(rotA), np.deg2rad(rotB)); a1, a2, a3 = R @ [L, 0, 0], R @ [0, L, 0], R @ [0, 0, L * asp]; u3 = R @ [0, 0, 1]
    n1 = int(np.ceil((dmax + 70) / L)) if mode in ("torus", "chimney") else 0
    n3 = int(np.ceil((dmax + 70) / (L * asp))) if mode in ("torus", "slab") else 0
    out = []
    for i in range(-n1, n1 + 1):
        for j in range(-n1, n1 + 1):
            for k in range(-n3, n3 + 1):
                if i == j == k == 0: continue
                Rt = axrot(u3, k * np.deg2rad(twist)) if (k and twist) else None
                t = i * a1 + j * a2 + k * a3; c = (Rt @ np.zeros(3) if Rt is not None else 0) + t
                if np.linalg.norm(c - SUN) - 70 > dmax: continue
                out.append((Rt, t))
    return out

def observe(cps, glim=21.0, dmax=400, scramble=None):
    """Counts map (nside 32) of visible stars in the copies. scramble: rng -> put each copy in a random direction."""
    cnt = np.zeros(NPIX)
    for Rt, t in cps:
        Dc = np.linalg.norm(t - SUN); Mcut = glim - 5 * np.log10(max(Dc - 70, .01) * 100)
        n = np.searchsorted(GM, Mcut); P = GP[:n]; M = GM[:n]
        if n == 0: continue
        if Rt is not None: P = P @ Rt.T
        X = P + t - SUN
        if scramble is not None:                        # rotate the whole copy about the Sun to a random direction
            q = scramble.normal(size=3); q /= np.linalg.norm(q); c = (t - SUN) / Dc
            v = np.cross(c, q); s = np.linalg.norm(v); ang = np.arctan2(s, c @ q)
            if s > 1e-9: X = X @ axrot(v / s, ang).T
        d = np.linalg.norm(X, axis=1); sb = X[:, 2] / d
        A = .7 * .1 / np.maximum(np.abs(sb), .02) * (1 - np.exp(-d * np.maximum(np.abs(sb), .02) / .1))
        ok = (M + 5 * np.log10(d * 100) + A <= glim) & (d <= dmax)
        if ok.any():
            _, pix = TREE.query(X[ok] / d[ok, None]); np.add.at(cnt, pix, 1)
    return cnt

SIN_D = np.sin(np.deg2rad(1.5))
def hough(w):
    h = np.zeros(NPIX)
    for s in range(0, NPIX, 1024):
        h[s:s + 1024] = (np.abs(VPIX[s:s + 1024] @ VPIX.T) < SIN_D) @ w
    return h

# ---------------------------------------------------------------- Mollweide raster (Galactic)
nx = 640; ny = nx // 2
x = np.linspace(-2 * np.sqrt(2), 2 * np.sqrt(2), nx); y = np.linspace(-np.sqrt(2), np.sqrt(2), ny)
X_, Y_ = np.meshgrid(x, y); INS = X_**2 / 8 + Y_**2 / 2 <= 1
t_ = np.arcsin(np.clip(Y_ / np.sqrt(2), -1, 1)); lat = np.arcsin(np.clip((2 * t_ + np.sin(2 * t_)) / np.pi, -1, 1))
lon = -np.pi * X_ / (2 * np.sqrt(2) * np.cos(t_) + 1e-12)
_, MIDX = TREE.query(g.ang2vec(np.pi / 2 - lat, lon).reshape(-1, 3)); MIDX = MIDX.reshape(ny, nx)
def img(m):
    a = np.asarray(m, float)[MIDX]; a[~INS] = np.nan; return a

MODELS = [
    ("Infinite space (no copies) + random clumps", None),
    ("3-torus, L = 120 kpc, lattice aligned", dict(mode="torus", L=120)),
    ("3-torus, L = 120 kpc, lattice tilted 30°/20°", dict(mode="torus", L=120, rotA=30, rotB=20)),
    ("Half-turn space E2, L = 120 kpc", dict(mode="torus", L=120, twist=180)),
    ("Slab, L = 80 kpc", dict(mode="slab", L=80)),
    ("3-torus, L = 60 kpc", dict(mode="torus", L=60)),
]
NNULL = 12
fig, axs = plt.subplots(len(MODELS), 2, figsize=(14, 3.6 * len(MODELS)), dpi=95)
fig.patch.set_facecolor("#07090f")
summary = []
for r_, (name, kw) in enumerate(MODELS):
    if kw is None:   # control: the copies of the 3-torus, all scrambled -> no alignments at all
        cps = copies("torus", 120); cnt = observe(cps, scramble=np.random.default_rng(99))
    else:
        cps = copies(**kw); cnt = observe(cps)
    w = np.log1p(cnt); h = hough(w)
    nulls = np.array([hough(np.log1p(observe(cps, scramble=np.random.default_rng(1000 + i)))) for i in range(NNULL)])
    z = (h - nulls.mean(0)) / (nulls.std(0) + 1e-9)
    summary.append((name, len(cps), z.max()))
    ax = axs[r_, 0]; im = img(w); ax.imshow(im, origin="lower", cmap="inferno", vmin=0, vmax=np.nanpercentile(im, 99.5))
    ax.set_title(f"{name}: sky ({len(cps)} copies)", color="w", fontsize=10); ax.axis("off")
    ax = axs[r_, 1]; im = img(z); ax.imshow(im, origin="lower", cmap="RdBu_r", vmin=-6, vmax=6)
    ax.set_title(f"pole space: excess great-circle alignment (max z = {z.max():.1f})", color="w", fontsize=10); ax.axis("off")
    print(f"{name:48s} copies {len(cps):5d}  max z {z.max():5.1f}  min z {z.min():5.1f}")
plt.tight_layout(); plt.savefig(f"{OUT}/sandbox.png", facecolor=fig.get_facecolor())
