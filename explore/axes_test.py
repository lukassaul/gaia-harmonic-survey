"""A-priori axis test: for every battery map, evaluate band-limited l=1..4 maps and the great-circle response at named
directions, ranked against all 12288 directions (two-sided percentile). Axial stats (even l, great circle) use max over +-axis.
-> results/axes/axes_test.csv, axes_summary.png"""
import os, sys; sys.path.insert(0, os.getcwd())
exec(open("explore/gc_battery.py").read().split('d = np.load("results/battery/maps_scalar.npz"')[0])
OUTA = "results/axes"; os.makedirs(OUTA, exist_ok=True)
G2I = g.R_ICRS2GAL.T                       # v_icrs = v_gal @ R_ICRS2GAL  (row vectors)
def gal(l, b): return g.ang2vec(np.deg2rad(90 - b), np.deg2rad(l)) @ g.R_ICRS2GAL
def ecl(lam, bet): return g.ang2vec(np.deg2rad(90 - bet), np.deg2rad(lam)) @ g.R_ICRS2ECL
AX = {"CMB dipole": gal(264.0, 48.3), "CMB low-l 'axis of evil'": gal(260, 60), "celestial pole": np.array([0, 0, 1.0]),
      "ecliptic pole (scan-law control)": ecl(0, 90), "Galactic pole": gal(0, 90), "Galactic centre": gal(0, 0), "Galactic rotation (l=90)": gal(90, 0),
      "solar apex (LSR)": gal(47.8, 23.7), "ISN He upwind (heliosphere)": ecl(255.7, 5.1), "IBEX ribbon centre": ecl(221.0, 39.0),
      "supergalactic pole": gal(47.4, 6.3), "Virgo cluster": gal(283.8, 74.5)}
PIX = {k: int(np.argmax(V @ (v/np.linalg.norm(v)))) for k, v in AX.items()}; APIX = {k: int(np.argmax(-V @ (v/np.linalg.norm(v)))) for k, v in AX.items()}
def deg32(m):
    m = np.asarray(m, float); return m if m.size == 12288 else np.nanmean(m.reshape(12288, -1), 1)
rows = []
for rel in ("battery", "battery_dr4"):
    D = np.load(f"results/{rel}/maps_scalar.npz", allow_pickle=True); names = D["names"]
    for kind in ("raw", "resid5"):
        Z = D[kind]
        for mi, nm in enumerate(names):
            f = deg32(Z[:, mi] if Z.shape[0] != len(names) else Z[mi]); ok = np.isfinite(f) & (W > 0); f = np.where(ok, f - np.nanmean(f[ok]), 0)*W
            a = S.alm(f); stats = {}
            for l in (1, 2, 3, 4):
                b_ = np.zeros_like(a); b_[l] = a[l]; stats[f"l{l}"] = S.synth(b_)
            stats["gc"] = S.synth(K[:, None]*a)
            for st, m in stats.items():
                srt = np.sort(m)
                for ax in AX:
                    v = m[PIX[ax]]
                    if st in ("l2", "l4", "gc"): v = max(v, m[APIX[ax]], key=abs)   # axial: either end
                    pct = np.searchsorted(srt, v)/m.size; rows.append(dict(release=rel.replace("battery", "dr3").replace("dr3_dr4", "dr4"), kind=kind, map=nm, stat=st, axis=ax, pct=round(pct, 4)))
    print(rel, "done", flush=True)
R = pd.DataFrame(rows); R["extreme"] = (R.pct < 0.01) | (R.pct > 0.99); R.to_csv(f"{OUTA}/axes_test.csv", index=False)
T = R.groupby(["release", "kind", "axis"]).extreme.mean().unstack([0, 1]).round(3)
print("fraction of (map, statistic) pairs in the extreme 2% (chance = 0.02, but axial stats ~0.04):"); print(T.to_string())
fig, ax = plt.subplots(figsize=(11, 6), dpi=110); T.plot.barh(ax=ax); ax.axvline(0.02, color="k", ls=":"); ax.set_xlabel("fraction of map-statistics in extreme 2% at this axis")
ax.set_title("A-priori axis test across all survey maps (dotted: chance for a signed statistic)"); plt.tight_layout(); plt.savefig(f"{OUTA}/axes_summary.png")
