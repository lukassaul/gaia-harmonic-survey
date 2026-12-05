"""Mid-shell parallax great-circle excess: locate poles; rescore after removing the Galactic-latitude profile. Run from repo root."""
import os, sys; sys.path.insert(0, os.getcwd())
src = open("explore/gc_parallax_diag.py").read().split("s_scan, z_scan = score(")[0].replace('sys.path.insert(0, os.getcwd())', '')
exec(src)
Vg = V @ g.R_ICRS2GAL.T; gt, gp = g.vec2ang(Vg); GL, GB = np.rad2deg(gp), 90 - np.rad2deg(gt)
for nm in ["mid G<16 | mean parallax", "mid red | mean parallax", "mid all | mean parallax"]:
    s0, z = score(M[:, names.index(nm)]); ismax = np.all(z[:, None] >= z[NB], axis=1)
    pk = np.where(ismax & (GB >= 0))[0]; pk = pk[np.argsort(-z[pk])][:8]
    print(f"\n{nm} (sig {s0:.1f}): strongest poles (one of each antipodal pair)")
    for k in pk: print(f"   pole (l, b) = ({GL[k]:6.1f}, {GB[k]:5.1f})   z = {z[k]:.1f}   -> great circle tilted {90-abs(GB[k]):4.1f} deg from the Galactic plane")
    hi = z > 3; print(f"   fraction of z>3 poles with |b| > 60 deg (i.e. circles within 30 deg of plane orientation): {np.mean(np.abs(GB[hi]) > 60):.2f}  (random: {1-np.sin(np.deg2rad(60)):.2f})")
print("\nRemove the mean Galactic-latitude profile (1-deg bins, inside the mask), then rescore:")
bb = np.floor(GB).astype(int)
for nm in [n for n in names if n.startswith("mid") and n.endswith("mean parallax")] + ["near all | mean parallax", "far all | mean parallax"]:
    f0 = M[:, names.index(nm)].copy(); ok = np.isfinite(f0) & (W > 0)
    prof = pd.Series(f0[ok]).groupby(bb[ok]).median()
    r = f0 - prof.reindex(bb).values
    s0, _ = score(f0); s1, _ = score(r)
    print(f"  {nm:30s} before {s0:5.1f}   after removing latitude profile {s1:5.1f}   (latitude profile explains {1-np.nanvar(r[ok])/np.nanvar(f0[ok]):.0%} of the variance)")
