"""Matched-circle statistic (Cornish, Spergel & Starkman 1998) for back-to-back circle pairs.
For centre n and radius alpha, sample f on circle C1 (around n) and C2 (around -n) at K points with a shared frame;
S(psi) = 2 <f1(phi) f2(+-phi + psi)> / <f1^2 + f2^2> for both orientations; returns max over psi.
Back-to-back pairs cover every pure translation (and screw motions via the phase psi)."""
import numpy as np
def frame(n):
    h = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0]); e1 = np.cross(n, h); e1 /= np.linalg.norm(e1); return e1, np.cross(n, e1)
def circle_pts(n, alpha, K):
    e1, e2 = frame(n); ph = 2*np.pi*np.arange(K)/K
    ring = np.sin(alpha)*(np.cos(ph)[:, None]*e1 + np.sin(ph)[:, None]*e2); return np.cos(alpha)*n + ring, -np.cos(alpha)*n + ring
def S_pair(f1, f2):
    f1 = f1 - f1.mean(); f2 = f2 - f2.mean(); den = np.mean(f1**2 + f2**2) + 1e-30; F1 = np.fft.fft(f1)
    same = np.fft.ifft(np.conj(F1)*np.fft.fft(f2)).real/len(f1); flip = np.fft.ifft(np.conj(F1)*np.fft.fft(f2[::-1])).real/len(f1)
    return 2*max(same.max(), flip.max())/den
def scan(sample, centres, alphas, K=256):
    """sample(vectors[N,3]) -> field values. centres: unit vectors (half sky suffices). Returns S[centre, alpha]."""
    out = np.zeros((len(centres), len(alphas)))
    for i, n in enumerate(centres):
        for j, a in enumerate(alphas):
            p1, p2 = circle_pts(n, a, K); out[i, j] = S_pair(sample(p1), sample(p2))
    return out
