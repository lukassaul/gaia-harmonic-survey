"""Even/odd 'zig-zag' audit of every battery map.

Alternation statistic: fit a smooth quadratic to log C_l vs log l over a range, take residuals r_l,
A = mean((-1)^l r_l)  (A>0: even-l excess, A<0: odd-l excess), t = A / (std(r)/sqrt(N)).
Computed in two l ranges (2-12, 13-64) for three versions of each map:
  raw      : full sky
  masked   : |b| > 20 deg  (removes the Galactic disc; an antipodally symmetric mask preserves parity)
  cleaned  : masked + regression on scanning-law templates (nobs, nobs^2, 1/sqrt(nobs))
Verdict per map: none / disc / scanning / disc+scanning / UNEXPLAINED (|t|>3 survives both).
Vector maps: same statistic on the VSH 'scan sector' (S even, T odd) vs 'clean sector' (S odd, T even).
Run after explore/battery.py:  python explore/zigzag.py -> results/zigzag/
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import gaia_sht as g
exec(open(os.path.join(os.path.dirname(__file__), "_sht32.py")).read())   # alm(), cl(), TH, PH, BGAL, LMAX

OUT = "results/zigzag"; os.makedirs(OUT, exist_ok=True)
d = np.load("results/battery/maps_scalar.npz", allow_pickle=True)
names = list(d["names"]); Z = d["raw"].astype(float)
RANGES = {"low": (2, 12), "high": (13, 64)}
TCUT = 3.0

def alternation(c):
    out = {}
    for k, (lo, hi) in RANGES.items():
        l = np.arange(lo, hi + 1); y = np.log(np.maximum(c[lo:hi + 1], 1e-30)); x = np.log(l)
        r = y - np.polyval(np.polyfit(x, y, 2), x)
        A = np.mean((-1.0) ** l * r); se = np.std(r) / np.sqrt(len(l))
        out[k] = (A, A / se if se > 0 else 0)
    return out

mask = np.abs(BGAL) > 20
s = Z[:, names.index("all | scanning law (obs/src)")]
s = (s - np.nanmean(s)) / np.nanstd(s)
T = np.c_[np.ones_like(s), s, s**2, 1 / np.sqrt(np.clip(s - np.nanmin(s) + 1, 1e-3, None))]

rows = []
for j, nm in enumerate(names):
    m = Z[:, j]
    raw = alternation(cl(alm(m - np.nanmean(m))))
    mm = np.where(mask, m, np.nan); mm = mm - np.nanmean(mm)
    msk = alternation(cl(alm(mm)))
    ok = mask & np.isfinite(m) & np.all(np.isfinite(T), 1)
    if nm.startswith("all | scanning law"):
        cln = {k: (0.0, 0.0) for k in RANGES}
    else:
        coef, *_ = np.linalg.lstsq(T[ok], m[ok], rcond=None)
        cm = np.full_like(m, np.nan); cm[ok] = m[ok] - T[ok] @ coef
        cln = alternation(cl(alm(cm - np.nanmean(cm))))
    row = dict(map=nm)
    for k in RANGES:
        row[f"t_raw_{k}"], row[f"t_mask_{k}"], row[f"t_clean_{k}"] = raw[k][1], msk[k][1], cln[k][1]
        sig_raw, sig_msk, sig_cln = abs(raw[k][1]) > TCUT, abs(msk[k][1]) > TCUT, abs(cln[k][1]) > TCUT
        if not sig_raw and not sig_msk and not sig_cln: v = "none"
        elif sig_cln: v = "UNEXPLAINED (odd excess)" if cln[k][0] < 0 else "UNEXPLAINED"
        elif sig_raw and not sig_msk: v = "disc"
        elif sig_msk and not sig_cln: v = "scanning" if not sig_raw else "disc+scanning"
        else: v = "none"
        row[f"verdict_{k}"] = v
    rows.append(row)
R = pd.DataFrame(rows); R.round(2).to_csv(f"{OUT}/scalar_zigzag.csv", index=False)

# ---------------------------------------------------------------- vectors (from battery vsh.csv)
v = pd.read_csv("results/battery/vsh.csv")
v["sector"] = np.where((v.kind == "S") == (v.l % 2 == 0), "scan", "clean")
vrows = []
for (nm, ver), dd in v.groupby(["map", "version"]):
    ratio = dd[dd.sector == "scan"].C.sum() / dd[dd.sector == "clean"].C.sum()
    vrows.append(dict(map=nm, version=ver, scan_over_clean=ratio))
VR = pd.DataFrame(vrows).pivot(index="map", columns="version", values="scan_over_clean").round(2)
VR.to_csv(f"{OUT}/vector_sector_ratio.csv")

summ = {k: R[f"verdict_{k}"].value_counts().to_dict() for k in RANGES}
unexpl = R[(R.verdict_low.str.startswith("UNEX")) | (R.verdict_high.str.startswith("UNEX"))]
json.dump(dict(counts=summ, unexplained=unexpl["map"].tolist()), open(f"{OUT}/summary.json", "w"), indent=1)
print(json.dumps(summ, indent=1))
print(unexpl[["map", "t_raw_low", "t_mask_low", "t_clean_low", "verdict_low", "t_raw_high", "t_mask_high", "t_clean_high", "verdict_high"]].round(1).to_string())
print(VR.to_string())
