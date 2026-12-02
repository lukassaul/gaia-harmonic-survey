"""
gaia_sht.py — spatial-spectral decomposition of HEALPix-aggregated Gaia maps.
numpy/scipy/matplotlib only (no healpy/astropy).

  scalar maps   -> a_lm, C_l (pseudo-C_l with optional mask)
  proper motion -> vector spherical harmonics (spheroidal S / toroidal T) power per l,
                   rigid rotation + glide vectors, and a kinematic fit
                   (solar motion U,V,W scaled by parallax + Oort A,B,C,K)
"""
import numpy as np
from scipy.special import sph_harm_y

KAPPA = 4.740470  # km/s per (mas/yr * kpc)

# ICRS -> Galactic rotation (Hipparcos A_G'); rows = Galactic x,y,z in ICRS components
R_ICRS2GAL = np.array([
    [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
    [ 0.4941094278755837, -0.4448296299600112,  0.7469822444972189],
    [-0.8676661490190047, -0.1980763734312015,  0.4559837761750669]])
# ICRS -> ecliptic (J2000 obliquity)
_eps = np.deg2rad(23.4392911)
R_ICRS2ECL = np.array([[1, 0, 0],
                       [0, np.cos(_eps), np.sin(_eps)],
                       [0, -np.sin(_eps), np.cos(_eps)]])

# ---------------------------------------------------------------- HEALPix (nested)
_JRLL = np.array([2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4])
_JPLL = np.array([1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7])

def _compact_bits(v):
    v = v & 0x5555555555555555
    v = (v | (v >> 1)) & 0x3333333333333333
    v = (v | (v >> 2)) & 0x0F0F0F0F0F0F0F0F
    v = (v | (v >> 4)) & 0x00FF00FF00FF00FF
    v = (v | (v >> 8)) & 0x0000FFFF0000FFFF
    v = (v | (v >> 16)) & 0x00000000FFFFFFFF
    return v

def nest2ang(nside, ipix):
    """Nested HEALPix index -> (theta, phi) of pixel centre, radians (theta = colatitude)."""
    ipix = np.asarray(ipix, dtype=np.int64)
    npface = nside * nside
    face = ipix // npface
    ipf = ipix % npface
    ix, iy = _compact_bits(ipf), _compact_bits(ipf >> 1)
    jr = _JRLL[face] * nside - ix - iy - 1
    nr = np.where(jr < nside, jr, np.where(jr > 3 * nside, 4 * nside - jr, nside))
    z = np.where(jr < nside, 1 - nr**2 / (3.0 * nside**2),
        np.where(jr > 3 * nside, -(1 - nr**2 / (3.0 * nside**2)),
                 (2 * nside - jr) * 2.0 / (3.0 * nside)))
    kshift = np.where((jr >= nside) & (jr <= 3 * nside), (jr - nside) & 1, 0)
    jp = (_JPLL[face] * nr + ix - iy + 1 + kshift) // 2
    jp = np.where(jp > 4 * nside, jp - 4 * nside, jp)
    jp = np.where(jp < 1, jp + 4 * nside, jp)
    phi = (jp - (kshift + 1) * 0.5) * (np.pi / 2) / nr
    return np.arccos(np.clip(z, -1, 1)), phi

def ang2vec(theta, phi):
    st = np.sin(theta)
    return np.stack([st * np.cos(phi), st * np.sin(phi), np.cos(theta)], -1)

def vec2ang(v):
    v = v / np.linalg.norm(v, axis=-1, keepdims=True)
    return np.arccos(np.clip(v[..., 2], -1, 1)), np.mod(np.arctan2(v[..., 1], v[..., 0]), 2 * np.pi)

def basis(theta, phi):
    """Unit east (e_phi) and north (-e_theta) vectors."""
    e_east = np.stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)], -1)
    e_north = np.stack([-np.cos(theta) * np.cos(phi), -np.cos(theta) * np.sin(phi), np.sin(theta)], -1)
    return e_east, e_north

def rotate_field(theta, phi, east, north, R):
    """Rotate positions and a tangent vector field (east,north) by rotation matrix R."""
    ee, en = basis(theta, phi)
    v3 = east[:, None] * ee + north[:, None] * en
    th2, ph2 = vec2ang(ang2vec(theta, phi) @ R.T)
    ee2, en2 = basis(th2, ph2)
    v3r = v3 @ R.T
    return th2, ph2, np.sum(v3r * ee2, -1), np.sum(v3r * en2, -1)

# ---------------------------------------------------------------- scalar SHT
def map2alm(f, theta, phi, lmax, weight=None):
    """Quadrature a_lm = (4pi/Npix) sum f Y*_lm over pixel centres (equal-area pixels).
    f may contain NaN (treated as masked, i.e. zero).  Returns complex array [l, m>=0]."""
    npix = f.size
    f = np.where(np.isfinite(f), f, 0.0)
    if weight is not None:
        f = f * weight
    # group by ring (iso-latitude)
    th_r, ring = np.unique(np.round(theta, 12), return_inverse=True)
    m = np.arange(lmax + 1)
    Fm = np.zeros((th_r.size, lmax + 1), complex)
    np.add.at(Fm, ring, f[:, None] * np.exp(-1j * np.outer(phi, m)))
    L, M = np.meshgrid(np.arange(lmax + 1), m, indexing="ij")
    lam = sph_harm_y(L[..., None], M[..., None], th_r[None, None, :], 0.0).real  # [l,m,ring]
    lam[M > L] = 0
    return (4 * np.pi / npix) * np.einsum("lmr,rm->lm", lam, Fm)

def alm2cl(alm):
    lmax = alm.shape[0] - 1
    p = np.abs(alm) ** 2
    return (p[:, 0] + 2 * p[:, 1:].sum(1)) / (2 * np.arange(lmax + 1) + 1)

def anafast(f, theta, phi, lmax, mask=None):
    """Pseudo-C_l; with a binary mask, divided by f_sky (crude but fine for exploration)."""
    g = f.copy()
    fsky = 1.0
    if mask is not None:
        g = np.where(mask, g, np.nan)
        fsky = mask.mean()
    return alm2cl(map2alm(g - np.nanmean(g), theta, phi, lmax)) / fsky

# ---------------------------------------------------------------- vector harmonics (LSQ, low l)
def _real_Y(l, m, theta, phi):
    if m == 0:
        return sph_harm_y(l, 0, theta, phi).real
    y = sph_harm_y(l, abs(m), theta, phi)
    return np.sqrt(2) * (y.real if m > 0 else y.imag)

def vsh_design(theta, phi, lmax, h=1e-6):
    """Design matrix for real VSH: columns = (S_lm, T_lm) for l=1..lmax, m=-l..l.
    Returns X of shape (2*Npix, ncol) stacking [east; north], and labels."""
    cols, labels = [], []
    st = np.sin(theta)
    for l in range(1, lmax + 1):
        norm = 1 / np.sqrt(l * (l + 1))
        for m in range(-l, l + 1):
            dth = (_real_Y(l, m, theta + h, phi) - _real_Y(l, m, theta - h, phi)) / (2 * h)
            dph = (_real_Y(l, m, theta, phi + h) - _real_Y(l, m, theta, phi - h)) / (2 * h)
            S_e, S_n = norm * dph / st, -norm * dth
            cols.append(np.concatenate([S_e, S_n])); labels.append(("S", l, m))
            cols.append(np.concatenate([S_n, -S_e])); labels.append(("T", l, m))
    return np.array(cols).T, labels

def vsh_fit(theta, phi, east, north, lmax, w=None):
    """Weighted LSQ VSH fit. Returns coeffs, labels, power dict {('S'|'T', l): P_l}."""
    X, labels = vsh_design(theta, phi, lmax)
    y = np.concatenate([east, north])
    ok = np.isfinite(y)
    ww = np.ones_like(y) if w is None else np.concatenate([w, w])
    sw = np.sqrt(ww[ok])
    c, *_ = np.linalg.lstsq(X[ok] * sw[:, None], y[ok] * sw, rcond=None)
    power = {}
    for (k, l, m), ci in zip(labels, c):
        power[(k, l)] = power.get((k, l), 0) + ci**2
    return c, labels, power

def rot_glide_fit(theta, phi, east, north, w=None):
    """mu = omega x r + (g - (g.r) r).  Returns omega, g (3-vectors, same units as mu)."""
    r = ang2vec(theta, phi)
    ee, en = basis(theta, phi)
    rows_e, rows_n = [], []
    for k in range(3):
        u = np.zeros(3); u[k] = 1
        rot = np.cross(u, r)
        glide = u - (r @ u)[:, None] * r
        rows_e.append(np.c_[np.sum(rot * ee, -1), np.sum(glide * ee, -1)])
        rows_n.append(np.c_[np.sum(rot * en, -1), np.sum(glide * en, -1)])
    A = np.vstack([np.hstack([rows_e[k][:, [0]] for k in range(3)] + [rows_e[k][:, [1]] for k in range(3)]),
                   np.hstack([rows_n[k][:, [0]] for k in range(3)] + [rows_n[k][:, [1]] for k in range(3)])])
    y = np.concatenate([east, north]); ok = np.isfinite(y)
    ww = np.ones_like(y) if w is None else np.concatenate([w, w]); sw = np.sqrt(ww[ok])
    p, *_ = np.linalg.lstsq(A[ok] * sw[:, None], y[ok] * sw, rcond=None)
    return p[:3], p[3:]

# ---------------------------------------------------------------- kinematic (solar motion + Oort)
def kinematic_fit(l, b, mul, mub, plx, w=None):
    """Galactic frame, angles in rad, mu in mas/yr, mean parallax per pixel in mas.
    mu_l* = [plx (U sin l - V cos l) + (A cos2l - C sin2l + B) cos b] / kappa
    mu_b  = [plx (U cos l sin b + V sin l sin b - W cos b) - (A sin2l + C cos2l + K) sin b cos b] / kappa
    Returns dict U,V,W [km/s]; A,B,C,K [km/s/kpc] and 1-sigma (from scatter)."""
    sl, cl, sb, cb = np.sin(l), np.cos(l), np.sin(b), np.cos(b)
    s2, c2 = np.sin(2 * l), np.cos(2 * l)
    z = np.zeros_like(l)
    Xl = np.c_[plx * sl, -plx * cl, z, c2 * cb, cb, -s2 * cb, z]
    Xb = np.c_[plx * cl * sb, plx * sl * sb, -plx * cb, -s2 * sb * cb, z, -c2 * sb * cb, -sb * cb]
    X = np.vstack([Xl, Xb]) / KAPPA
    y = np.concatenate([mul, mub])
    ok = np.isfinite(y) & np.all(np.isfinite(X), 1)
    ww = np.ones_like(y) if w is None else np.concatenate([w, w]); sw = np.sqrt(ww[ok])
    Xw, yw = X[ok] * sw[:, None], y[ok] * sw
    p, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    res = yw - Xw @ p
    cov = np.linalg.inv(Xw.T @ Xw) * (res @ res) / (ok.sum() - p.size)
    names = ["U", "V", "W", "A", "B", "C", "K"]
    return {n: (v, e) for n, v, e in zip(names, p, np.sqrt(np.diag(cov)))}

# ---------------------------------------------------------------- loader
def load(csv, nside=64, idx="hpx6"):
    import pandas as pd
    df = pd.read_csv(csv)
    full = pd.DataFrame({idx: np.arange(12 * nside**2)}).merge(df, on=idx, how="left")
    th, ph = nest2ang(nside, full[idx].values)
    full["theta"], full["phi"] = th, ph
    full["ra"], full["dec"] = np.rad2deg(ph), 90 - np.rad2deg(th)
    v = ang2vec(th, ph)
    for name, R in [("gal", R_ICRS2GAL), ("ecl", R_ICRS2ECL)]:
        t2, p2 = vec2ang(v @ R.T)
        full[f"lon_{name}"], full[f"lat_{name}"] = p2, np.pi / 2 - t2
    return full
