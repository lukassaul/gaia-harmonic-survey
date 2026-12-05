"""Circle transform on the sphere (Funk-Hecke): for every pole n and circle radius alpha,

    h(n, alpha) = sum_l K_l(alpha, sigma) f_l(n),   f_l(n) = sum_m a_lm Y_lm(n),
    K_l = 2 pi * integral_{-1}^{1} K(mu) P_l(mu) dmu,   K(mu) = exp(-(arccos(mu) - alpha)^2 / (2 sigma^2))

i.e. the map convolved with a ring of radius alpha and Gaussian width sigma. alpha = 90 deg is the great-circle
(Hough) transform. The per-l maps f_l are computed once; any radius/width is then a weighted sum.
Geometry: HEALPix nested, as used by explore/_sht32.py (nside 32, lmax 64) or any nside passed in.
"""
import numpy as np
from scipy.special import sph_harm_y, eval_legendre
from .core import nest2ang


class CircleTransform:
    def __init__(self, nside=32, lmax=64):
        self.nside, self.lmax = nside, lmax
        self.npix = 12 * nside**2
        self.th, self.ph = nest2ang(nside, np.arange(self.npix))
        self.thr, self.ring = np.unique(np.round(self.th, 12), return_inverse=True)
        L, M = np.meshgrid(np.arange(lmax + 1), np.arange(lmax + 1), indexing="ij")
        lam = sph_harm_y(L[..., None], M[..., None], self.thr[None, None, :], 0.0).real
        lam[M > L] = 0
        self.lam = lam                                             # [l, m, ring]
        self.E = np.exp(-1j * np.outer(self.ph, np.arange(lmax + 1)))   # e^{-i m phi}  [pix, m]

    def alm(self, f):
        f = np.where(np.isfinite(f), f, 0.0)
        Fm = np.zeros((self.thr.size, self.lmax + 1), complex)
        np.add.at(Fm, self.ring, f[:, None] * self.E)
        return (4 * np.pi / self.npix) * np.einsum("lmr,rm->lm", self.lam, Fm)

    def per_l_maps(self, a):
        """f_l(n) for l = 0..lmax: array [l, pix] (real maps)."""
        w = np.ones(self.lmax + 1); w[1:] = 2.0
        Ec = np.conj(self.E)                                       # e^{+i m phi}
        out = np.empty((self.lmax + 1, self.npix))
        for l in range(self.lmax + 1):
            coef = a[l] * w                                        # [m]
            out[l] = np.real(np.sum(coef[None, :] * self.lam[l][:, self.ring].T * Ec, axis=1))
        return out

    def kernel(self, alpha_deg, sigma_deg, n=4000):
        mu = np.cos(np.linspace(0, np.pi, n)); th = np.arccos(mu)
        K = np.exp(-0.5 * ((th - np.deg2rad(alpha_deg)) / np.deg2rad(sigma_deg))**2)
        # integrate over mu with the trapezoid rule on the theta grid (dmu = sin(theta) dtheta)
        tt = np.linspace(0, np.pi, n); s = np.sin(tt)
        Kt = np.exp(-0.5 * ((tt - np.deg2rad(alpha_deg)) / np.deg2rad(sigma_deg))**2)
        return np.array([2 * np.pi * np.trapezoid(Kt * eval_legendre(l, np.cos(tt)) * s, tt) for l in range(self.lmax + 1)])

    def transform(self, F, alpha_deg=90.0, sigma_deg=1.5):
        """F = per_l_maps(...). Returns h(n) for one radius and width."""
        return self.kernel(alpha_deg, sigma_deg) @ F


# ---------------------------------------------------------------- fast synthesis, peaks, Steinhardt order parameters
def _synth(self, a):
    """Map from alm (real field): f(p) = sum_lm a_lm Y_lm(p)."""
    w = np.ones(self.lmax + 1); w[1:] = 2.0
    G = np.einsum("lm,lmr->mr", a * w[None, :], self.lam)          # [m, ring]
    return np.real(np.sum(G[:, self.ring].T * np.conj(self.E), axis=1))
CircleTransform.synth = _synth

def _pole_map(self, a, alpha_deg=90.0, sigma_deg=1.5):
    return self.synth(self.kernel(alpha_deg, sigma_deg)[:, None] * a)
CircleTransform.pole_map = _pole_map

def _phase_randomize(self, a, rng):
    b = a.copy()
    ph = np.exp(2j * np.pi * rng.random(a.shape)); b[:, 1:] = np.abs(a[:, 1:]) * ph[:, 1:]
    b[:, 0] = np.abs(a[:, 0]) * rng.choice([-1, 1], size=a.shape[0])
    return b
CircleTransform.phase_randomize = _phase_randomize

def _neighbours(self, k=9):
    if not hasattr(self, "_nb"):
        from scipy.spatial import cKDTree
        from .core import ang2vec
        V = ang2vec(self.th, self.ph); self._V = V
        _, self._nb = cKDTree(V).query(V, k=k)
    return self._nb
CircleTransform.neighbours = _neighbours

def _peaks(self, h, npk=24):
    """Directions (unit vectors) of the npk highest local maxima of a pole map."""
    nb = self.neighbours(); ismax = np.all(h[:, None] >= h[nb], axis=1)
    idx = np.where(ismax)[0]; idx = idx[np.argsort(-h[idx])][:npk]
    return self._V[idx], h[idx]
CircleTransform.peaks = _peaks

def steinhardt(dirs, ells=(2, 4, 6, 8, 10, 12)):
    """Bond-orientational order parameters Q_l of a set of directions (rotation invariant)."""
    from .core import vec2ang
    th, ph = vec2ang(dirs)
    out = {}
    for l in ells:
        q = np.array([np.mean(sph_harm_y(l, m, th, ph)) for m in range(-l, l + 1)])
        out[l] = float(np.sqrt(4 * np.pi / (2 * l + 1) * np.sum(np.abs(q)**2)))
    return out
