"""Steinhardt order parameters of great-circle (pole-space) peak constellations.
A. Sandbox universes vs scrambled nulls (validation; rotation invariance check).
B. Every DR3 battery map (raw and minus 8 shared modes) vs phase-randomized nulls (same C_l, random phases).
Statistic: S = sum_{l=4,6,...,12} Q_l^2 of the 24 strongest pole-space peaks; z = (S - mean_null) / std_null.
Run from repo root after battery.py: python explore/steinhardt.py -> results/steinhardt/
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
src = open(os.path.join(os.path.dirname(__file__), "greatcircle_sandbox.py")).read().split("MODELS = [")[0]
exec(src)
from gaia_sht.circles import CircleTransform, steinhardt
OUT2 = "results/steinhardt"; os.makedirs(OUT2, exist_ok=True)
CT = CircleTransform(32, 64); ELLS = (4, 6, 8, 10, 12); NPK = 24
def order(h):
    d, _ = CT.peaks(h, NPK); Q = steinhardt(d, ELLS); return Q, sum(v**2 for v in Q.values())

# ---------------------------------------------------------------- A. sandbox
MOD = [("control (scrambled copies)", None), ("3-torus L=120, aligned", dict(mode="torus", L=120)),
       ("3-torus L=120, tilted 30/20", dict(mode="torus", L=120, rotA=30, rotB=20)),
       ("half-turn E2, axis offset 30 kpc", dict(mode="torus", L=120, twist=180)),
       ("slab L=80", dict(mode="slab", L=80)), ("3-torus L=60", dict(mode="torus", L=60))]
rows = []
for name, kw in MOD:
    cps = copies("torus", 120) if kw is None else copies(**kw)
    if kw is not None and kw.get("twist"):      # offset the twist axis: rebuild copies with shifted rotation centre
        off = np.array([30.0, 0, 0]); cps = [((Rt, t + (off - Rt @ off)) if Rt is not None else (Rt, t)) for Rt, t in cps]
    sky = observe(cps, scramble=np.random.default_rng(99) if kw is None else None)
    Q, S = order(CT.pole_map(CT.alm(np.log1p(sky))))
    Sn = [order(CT.pole_map(CT.alm(np.log1p(observe(cps, scramble=np.random.default_rng(2000 + i))))))[1] for i in range(16)]
    z = (S - np.mean(Sn)) / np.std(Sn)
    rows.append(dict(model=name, **{f"Q{l}": round(Q[l], 3) for l in ELLS}, S=round(S, 3), S_null=round(np.mean(Sn), 3), z=round(z, 1)))
    print(rows[-1])
A = pd.DataFrame(rows); A.to_csv(f"{OUT2}/sandbox_order.csv", index=False)

# ---------------------------------------------------------------- B. every battery map
d = np.load("results/battery/maps_scalar.npz", allow_pickle=True); names = list(d["names"])
rng = np.random.default_rng(11); NNULL = 40; out = []
for ver in ["raw", "resid8"]:
    M = d[ver].astype(float)
    for j, nm in enumerate(names):
        m = M[:, j]; m = np.where(np.isfinite(m), m - np.nanmean(m), 0.0)
        a = CT.alm(m); K = CT.kernel(90, 1.5)[:, None]
        Q, S = order(CT.synth(K * a))
        Sn = np.array([order(CT.synth(K * CT.phase_randomize(a, rng)))[1] for _ in range(NNULL)])
        out.append(dict(map=nm, version=ver, **{f"Q{l}": Q[l] for l in ELLS}, S=S, z=(S - Sn.mean()) / Sn.std(),
                        p=float((Sn >= S).mean())))
B = pd.DataFrame(out); B.round(4).to_csv(f"{OUT2}/battery_order.csv", index=False)

fig, axs = plt.subplots(1, 2, figsize=(15, 5.2), dpi=110)
ax = axs[0]
for ver, col in [("raw", "#8ecae6"), ("resid8", "#ffb547")]:
    b = B[B.version == ver]; ax.scatter(b.Q4, b.Q6, s=14, alpha=.7, color=col, label=f"Gaia maps ({ver})")
ax.scatter(A.Q4, A.Q6, s=70, marker="*", color="#ef476f", label="sandbox universes")
for _, r in A.iterrows(): ax.annotate(r.model.split(",")[0], (r.Q4, r.Q6), fontsize=7, xytext=(4, 3), textcoords="offset points")
ax.scatter([0.764], [0.354], marker="s", color="k", label="ideal simple cubic"); ax.set_xlabel("$Q_4$"); ax.set_ylabel("$Q_6$")
ax.set_title("Orientational order of the 24 strongest great-circle poles"); ax.legend(fontsize=7)
ax = axs[1]
for ver, col in [("raw", "#8ecae6"), ("resid8", "#ffb547")]:
    ax.hist(B[B.version == ver].z, bins=40, alpha=.6, color=col, label=ver)
ax.axvline(3, color="k", ls=":"); ax.set_xlabel("order significance z (vs phase-randomized nulls)"); ax.set_ylabel("maps")
ax.set_title("How ordered is each Gaia map's great-circle constellation?"); ax.legend()
plt.tight_layout(); plt.savefig(f"{OUT2}/order_overview.png")
print(B.sort_values("z", ascending=False).head(15)[["map", "version", "Q4", "Q6", "S", "z", "p"]].round(3).to_string(index=False))
