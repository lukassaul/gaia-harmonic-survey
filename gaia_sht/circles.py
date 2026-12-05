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
