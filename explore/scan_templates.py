"""Zig-zag audit v2: regress every battery map (|b|>20, Magellanic Clouds excluded) on full scan-geometry templates
(number of observations, visibility periods, scan-direction strengths k1-4, scan-direction mean angles k1-4,
matched transits; with squares and sin/cos of angles), then re-measure the even/odd alternation of the residual.
Run from repo root after battery.py: python explore/scan_templates.py -> results/zigzag/scan_template_audit.csv
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import gaia_sht as g
exec(open(os.path.join(os.path.dirname(__file__), "_sht32.py")).read())
s = pd.read_csv("data/dr3/06_scan_geometry_l6.csv.gz"); s["hp"] = (s.hpx6 // 4).astype(int)
a = s.groupby("hp").sum(numeric_only=True)
def full(x):
    o = np.full(NPIX, np.nan); o[x.index.values] = x.values; return o
base = {k: full(a[f"s_{k}"] / a.n) for k in ["nobs", "vis", "k1", "k2", "k3", "k4", "mt"]}
ang = {k: full(a[f"s_{k}"] / a.n) for k in ["m1", "m2", "m3", "m4"]}
cols = []
for v in base.values():
    z = (v - np.nanmean(v)) / np.nanstd(v); cols += [z, z**2]
for i, (k, v) in enumerate(ang.items(), 1):
    cols += [np.sin(np.deg2rad(v) * i), np.cos(np.deg2rad(v) * i)]
T = np.c_[np.ones(NPIX), np.array(cols).T]
v3 = g.ang2vec(TH, PH)
lmc = g.ang2vec(np.deg2rad(90 + 69.75), np.deg2rad(80.89)); smc = g.ang2vec(np.deg2rad(90 + 72.83), np.deg2rad(13.19))
sel = (np.abs(BGAL) > 20) & (v3 @ lmc < np.cos(np.deg2rad(12))) & (v3 @ smc < np.cos(np.deg2rad(8))) & np.all(np.isfinite(T), 1)

def alt_t(c, lo=13, hi=64):
    l = np.arange(lo, hi + 1); y = np.log(np.maximum(c[lo:hi + 1], 1e-30)); x = np.log(l)
    r = y - np.polyval(np.polyfit(x, y, 2), x); return np.mean((-1.0) ** l * r) / (np.std(r) / np.sqrt(len(l)))

d = np.load("results/battery/maps_scalar.npz", allow_pickle=True); names = list(d["names"]); Z = d["raw"].astype(float)
rows = []
for j, nm in enumerate(names):
    m = Z[:, j]; ok = sel & np.isfinite(m)
    mm = np.where(ok, m, np.nan); mm -= np.nanmean(mm)
    t_before = alt_t(cl(alm(mm)))
    coef, *_ = np.linalg.lstsq(T[ok], m[ok], rcond=None)
    r = np.full(NPIX, np.nan); r[ok] = m[ok] - T[ok] @ coef; r -= np.nanmean(r)
    R2 = 1 - np.nanvar(r[ok]) / np.nanvar(m[ok])
    t_after = alt_t(cl(alm(r)))
    rows.append(dict(map=nm, R2_scan=R2, t_even_before=t_before, t_even_after=t_after))
A = pd.DataFrame(rows)
A["verdict"] = np.where(A.t_even_before.abs() < 3, "no zig-zag",
               np.where(A.t_even_after.abs() < 3, "explained by scan geometry",
               np.where(A.t_even_after < -3, "ODD excess remains", "even excess remains")))
A.round(3).to_csv("results/zigzag/scan_template_audit.csv", index=False)
print(A.verdict.value_counts().to_string())
print(A[A.verdict.str.contains("remains")].sort_values("t_even_after", ascending=False).round(2).to_string(index=False))
