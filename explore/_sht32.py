# Shared fast SHT for nside=32 nested geometry (exec'd by explore scripts). Defines TH, PH, BGAL, LMAX, alm(), cl().
import numpy as _np
from scipy.special import sph_harm_y as _Y
import gaia_sht as _g
NS = 32; NPIX = 12 * NS**2; LMAX = 64
TH, PH = _g.nest2ang(NS, _np.arange(NPIX))
_GT, _ = _g.vec2ang(_g.ang2vec(TH, PH) @ _g.R_ICRS2GAL.T); BGAL = 90 - _np.rad2deg(_GT)
_thr, _ring = _np.unique(_np.round(TH, 12), return_inverse=True)
_M = _np.arange(LMAX + 1); _E = _np.exp(-1j * _np.outer(PH, _M))
_L, _MM = _np.meshgrid(_np.arange(LMAX + 1), _M, indexing="ij")
_LAM = _Y(_L[..., None], _MM[..., None], _thr[None, None, :], 0.0).real; _LAM[_MM > _L] = 0
def alm(f):
    f = _np.where(_np.isfinite(f), f, 0.0)
    Fm = _np.zeros((_thr.size, LMAX + 1), complex); _np.add.at(Fm, _ring, f[:, None] * _E)
    return (4 * _np.pi / NPIX) * _np.einsum("lmr,rm->lm", _LAM, Fm)
def cl(a, b=None):
    b = a if b is None else b; p = (a * _np.conj(b)).real
    return (p[:, 0] + 2 * p[:, 1:].sum(1)) / (2 * _np.arange(a.shape[0]) + 1)
