"""Score the pre-registered DR4 predictions (PROTOCOL.md section 7, approved in commit 35d2422) and the generic rule.
P1-P6 and the generic DR4-DR3 difference rule here; P7-P9 need DR4 quasar data (not yet downloaded).
Where section 7 gives no numeric threshold (P2, P5, P6) the operational criterion used is stated in the output.
Run from repo root after `RELEASE=dr4 python explore/battery.py`: python explore/dr4_predictions.py -> results/dr4/"""
import os, sys, json
sys.path.insert(0, os.getcwd())
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
import gaia_sht as g
exec(open("explore/_sht32.py").read())
OUT = "results/dr4"; os.makedirs(OUT, exist_ok=True)
D3 = np.load("results/battery/maps_scalar.npz", allow_pickle=True); D4 = np.load("results/battery_dr4/maps_scalar.npz", allow_pickle=True)
names = list(D3["names"]); assert names == list(D4["names"])
V3 = g.ang2vec(TH, PH); GT, GP = g.vec2ang(V3 @ g.R_ICRS2GAL.T); L = np.rad2deg(GP); L180 = np.where(L > 180, L - 360, L); B = 90 - np.rad2deg(GT)
res = {}
def corr(a, b):
    ok = np.isfinite(a) & np.isfinite(b); return float(np.corrcoef(a[ok], b[ok])[0, 1])

# ---------------- P1: Sagittarius strip
def strip_stats(rel):
    D = D3 if rel == "dr3" else D4
    c = D["raw"][:, names.index("far G>20 | mean BP-RP")].astype(float)
    box = lambda l0, l1: (L180 >= l0) & (L180 <= l1) & (B >= -25) & (B <= -17)
    strip, west, east = np.nanmedian(c[box(4, 9)]), np.nanmedian(c[box(-9, -4)]), np.nanmedian(c[box(12, 17)])
    s = pd.read_csv(f"data/{rel}/02c_far.csv.gz"); s = s[s.gbin >= 10]
    a = s.groupby(s.hpx5.astype(int))[["n", "s_ra", "s_de"]].sum()
    th, ph = g.nest2ang(32, a.index.values); gt, gp = g.vec2ang(g.ang2vec(th, ph) @ g.R_ICRS2GAL.T)
    la = np.rad2deg(gp); la = np.where(la > 180, la - 360, la); ba = 90 - np.rad2deg(gt)
    def pm(l0, l1):
        m = (la >= l0) & (la <= l1) & (ba >= -25) & (ba <= -17); n = a.n[m].sum(); return np.array([a.s_ra[m].sum() / n, a.s_de[m].sum() / n])
    ps, pf = pm(4, 9), 0.5 * (pm(-9, -4) + pm(12, 17)); sgr = np.array([-2.69, -1.36])
    f = (ps - pf) / (sgr - pf)
    return dict(colour_contrast=float(strip - 0.5 * (west + east)), f_ra=float(f[0]), f_de=float(f[1]))
p1 = {r: strip_stats(r) for r in ["dr3", "dr4"]}
ok_pos = (p1["dr4"]["colour_contrast"] < 0) and (p1["dr4"]["colour_contrast"] <= 0.5 * p1["dr3"]["colour_contrast"])
ok_f = all(0.23 <= p1["dr4"][k] <= 0.35 for k in ["f_ra", "f_de"])
res["P1"] = dict(values=p1, criterion="strip bluer than neighbours with >=50% of DR3 contrast; both PM member fractions in 0.28-0.30 +/- 0.05",
                 verdict="PASS" if ok_pos and ok_f else "FAIL")

# ---------------- P2: strongest outlier locations (shared-mode residuals, top-5 pixels per map, 5-deg cells)
def outlier_cells(D):
    M = D["resid8"].astype(float); hits = []
    for j in range(M.shape[1]):
        x = M[:, j]; z = (x - np.nanmedian(x)) / (1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x))))
        for k in np.argsort(-np.nan_to_num(np.abs(z)))[:5]:
            if abs(z[k]) > 8: hits.append((round(L[k] / 5) * 5 % 360, round(B[k] / 5) * 5))
    return pd.Series(hits).value_counts()
NAMED = {"bulge / Baade's window": lambda l, b: (l <= 10 or l >= 355) and -10 <= b <= 0, "anticentre / Perseus": lambda l, b: 140 <= l <= 185 and abs(b) <= 5,
         "Orion-Mon-CMa": lambda l, b: 200 <= l <= 225 and abs(b) <= 10, "Cygnus X": lambda l, b: 70 <= l <= 90 and abs(b) <= 5,
         "LMC": lambda l, b: 270 <= l <= 290 and -40 <= b <= -25, "SMC": lambda l, b: 295 <= l <= 310 and -50 <= b <= -40}
p2 = {}
for rel, D in [("dr3", D3), ("dr4", D4)]:
    top = outlier_cells(D).head(25); found = {n: bool(any(f(l, b) for (l, b) in top.index)) for n, f in NAMED.items()}
    p2[rel] = dict(found=found, top_cells=[f"({l},{b}):{c}" for (l, b), c in top.head(12).items()])
res["P2"] = dict(values=p2, criterion="each named region present among the 25 densest 5-deg cells of |z|>8 residual outliers (operational; no number in section 7)",
                 verdict="PASS" if all(p2["dr4"]["found"].values()) else ("PARTIAL" if sum(p2["dr4"]["found"].values()) >= 4 else "FAIL"))

# ---------------- P3 / P4: shared modes
C3, C4 = D3["components"].astype(float), D4["components"].astype(float); vf3, vf4 = D3["var_frac"], D4["var_frac"]
def best(i):
    cs = [abs(corr(C3[:, i], C4[:, k])) for k in range(8)]; k = int(np.argmax(cs)); return cs[k], k
p3 = {f"mode{i+1}": dict(best_corr=round(best(i)[0], 3), dr4_mode=best(i)[1] + 1, var_dr3=round(float(vf3[i]), 3), var_dr4=round(float(vf4[best(i)[1]]), 3)) for i in [0, 1, 4]}
res["P3"] = dict(values=p3, criterion="each of DR3 modes 1,2,5 matched by a DR4 mode with |r| > 0.8",
                 verdict="PASS" if all(v["best_corr"] > 0.8 for v in p3.values()) else "FAIL")
b7, k7 = best(6)
sl3 = D3["raw"][:, names.index("all | scanning law (obs/src)")]; sl4 = D4["raw"][:, names.index("all | scanning law (obs/src)")]
res["P4"] = dict(values=dict(dr3_mode7_best_corr_in_dr4=round(b7, 3), dr4_mode=k7 + 1, scanning_law_map_corr_dr3_dr4=round(corr(sl3, sl4), 3)),
                 criterion="best |r| between DR3 mode 7 and any DR4 mode < 0.5", verdict="PASS" if b7 < 0.5 else "FAIL")

# ---------------- P5 / P6: parallax lobes (raw mas maps, low-l power at |b|>20)
def plx_map(rel, shell, gsel):
    s = pd.read_csv(f"data/{rel}/{shell}.csv.gz"); s = s[gsel(s.gbin)]
    a = s.groupby(s.hpx5.astype(int))[["n", "s_plx"]].sum(); a = a[a.n >= 5]
    m = np.full(NPIX, np.nan); m[a.index.values] = (a.s_plx / a.n).values; return m
def lowl(m):
    x = np.where(np.abs(BGAL) > 20, m, np.nan); x = x - np.nanmean(x); c = cl(alm(x)); return float(np.sum((2 * np.arange(2, 11) + 1) * c[2:11]))
p5 = {}
for tag, shell in [("P5", "02c_far"), ("P6", "02a_near")]:
    m3, m4 = plx_map("dr3", shell, lambda gb: gb >= 10), plx_map("dr4", shell, lambda gb: gb >= 10)
    sel = np.abs(BGAL) > 20
    p5[tag] = dict(lowl_power_ratio_dr4_dr3=round(lowl(m4) / lowl(m3), 3), pattern_corr=round(corr(np.where(sel, m3, np.nan), np.where(sel, m4, np.nan)), 3),
                   corr_with_own_scanlaw_dr3=round(corr(np.where(sel, m3, np.nan), np.where(sel, sl3, np.nan)), 3),
                   corr_with_own_scanlaw_dr4=round(corr(np.where(sel, m4, np.nan), np.where(sel, sl4, np.nan)), 3))
res["P5"] = dict(values=p5["P5"], criterion="far G>20 mean parallax: l=2-10 power ratio DR4/DR3 < 1 (smaller) and pattern corr < 0.9 (different shape) (operational)",
                 verdict="PASS" if p5["P5"]["lowl_power_ratio_dr4_dr3"] < 1 and p5["P5"]["pattern_corr"] < 0.9 else "FAIL")
res["P6"] = dict(values=p5["P6"], criterion="near G>20 mean parallax: l=2-10 power ratio DR4/DR3 < 1 (weaker) (operational)",
                 verdict="PASS" if p5["P6"]["lowl_power_ratio_dr4_dr3"] < 1 else "FAIL")
for p in ["P7", "P8", "P9"]: res[p] = dict(verdict="PENDING", note="needs DR4 quasar aggregate (gaia_crf4 query not yet run)")

# ---------------- generic rule: DR4 - DR3 difference maps
_, NBR = cKDTree(V3).query(V3, k=9); flags = []
for j, nm in enumerate(names):
    d = D4["raw"][:, j].astype(float) - D3["raw"][:, j].astype(float)
    z = (d - np.nanmedian(d)) / (1.4826 * np.nanmedian(np.abs(d - np.nanmedian(d))))
    hot = np.nan_to_num(np.abs(z)) > 5; seen = np.zeros(NPIX, bool)
    for p in np.where(hot)[0]:
        if seen[p]: continue
        comp, stack = [], [p]; seen[p] = True
        while stack:
            q = stack.pop(); comp.append(q)
            for r in NBR[q]:
                if hot[r] and not seen[r]: seen[r] = True; stack.append(r)
        if len(comp) >= 4:
            c = np.array(comp); k = c[np.argmax(np.abs(z[c]))]
            flags.append(dict(map=nm, n_pix=len(c), max_abs_z=round(float(np.abs(z[c]).max()), 1), l=round(L[k], 1), b=round(B[k], 1), sign=int(np.sign(z[k]))))
F = pd.DataFrame(flags); F.to_csv(f"{OUT}/generic_rule_flags.csv", index=False)
res["generic_rule"] = dict(n_flagged_features=int(len(F)), n_maps_with_flags=int(F["map"].nunique()) if len(F) else 0)
json.dump(res, open(f"{OUT}/predictions_scored.json", "w"), indent=1, default=str)
for k, v in res.items():
    print(f"\n{k}: {v.get('verdict', '')}"); print("  ", json.dumps(v.get("values", v), default=str)[:900])

# ---------------- P2 as written: odd-part AND shared-mode residual outliers (odd part folded so each antipodal pair counts once)
_, ANTI = cKDTree(V3).query(-V3)
def odd_cells(D):
    Z = D["raw"].astype(float); O = (Z - Z[ANTI]) / 2; hits = []
    for j in range(O.shape[1]):
        x = O[:, j]; z = x / (1.4826 * np.nanmedian(np.abs(x)) + 1e-12)
        for k in np.argsort(-np.nan_to_num(np.abs(z)))[:6:2]:
            if abs(z[k]) > 8:
                l, b = L[k], B[k]
                if b > 0: l, b = (l + 180) % 360, -b
                hits.append((round(l / 5) * 5 % 360, round(b / 5) * 5))
    return pd.Series(hits).value_counts()
p2b = {}
for rel, D in [("dr3", D3), ("dr4", D4)]:
    cells = pd.concat([outlier_cells(D).head(25), odd_cells(D).head(25)])
    found = {n: bool(any(f(l, b) for (l, b) in cells.index)) for n, f in NAMED.items()}
    p2b[rel] = found
res["P2"] = dict(values=p2b, criterion="each named region among the 25 densest cells of |z|>8 outliers in the shared-mode residuals OR the folded odd parts (as written in section 7)",
                 verdict="PASS" if all(p2b["dr4"].values()) else ("PARTIAL" if sum(p2b["dr4"].values()) >= 4 else "FAIL"))
json.dump(res, open(f"{OUT}/predictions_scored.json", "w"), indent=1, default=str)
print("\nP2 (odd + shared-mode):", res["P2"]["verdict"], json.dumps(p2b))
