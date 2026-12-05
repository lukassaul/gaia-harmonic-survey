"""Diagnose the highest-scoring density map (mid red | log density): pole locations, latitude-profile removal,
scan-template removal, and persistence in DR4 (pole-map correlation). Same detector and surrogates as gc_battery.py.
Run from repo root: python explore/gc_density_diag.py"""
import os, sys
sys.path.insert(0, os.getcwd())
src = open("explore/gc_parallax_diag.py").read().split("s_scan, z_scan = score(")[0].replace("sys.path.insert(0, os.getcwd())", "")
exec(src)
D4 = np.load("results/battery_dr4/maps_scalar.npz", allow_pickle=True); M4 = D4["raw"].astype(float)
Vg = V @ g.R_ICRS2GAL.T; gt, gp = g.vec2ang(Vg); GL, GB = np.rad2deg(gp), 90 - np.rad2deg(gt); bb = np.floor(GB).astype(int)
def delat(f0):
    ok = np.isfinite(f0) & (W > 0); prof = pd.Series(f0[ok]).groupby(bb[ok]).median(); return f0 - prof.reindex(bb).values
for nm in ["mid red | log density", "far all | log density", "far G16-18 | log density", "mid all | log density"]:
    f3, f4 = M[:, names.index(nm)], M4[:, names.index(nm)]
    s3, z3 = score(f3); s4, z4 = score(f4)
    ismax = np.all(z3[:, None] >= z3[NB], axis=1); pk = np.where(ismax & (GB >= 0))[0]; pk = pk[np.argsort(-z3[pk])][:5]
    hi = z3 > 3
    sl, _ = score(delat(f3)); r, R2 = detemplate(f3); st, _ = score(r); sboth, _ = score(delat(r))
    print(f"\n{nm}")
    print(f"  DR3 score {s3:5.1f} | DR4 score {s4:5.1f} | DR3-vs-DR4 pole-map correlation {np.corrcoef(z3, z4)[0,1]:+.2f}")
    print(f"  strongest DR3 poles (l,b): " + ", ".join(f"({GL[k]:.0f},{GB[k]:.0f}) z={z3[k]:.1f}" for k in pk))
    print(f"  fraction of z>3 poles with b>60 (plane-aligned circles): {np.mean(np.abs(GB[hi])>60):.2f} (random 0.13)")
    print(f"  after removing latitude profile: {sl:5.1f} | after scan templates (R2={R2:.2f}): {st:5.1f} | after both: {sboth:5.1f}")
