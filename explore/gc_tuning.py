"""Tune the great-circle response on sandbox skies: band width sigma, lowest multipole l_min, input transform.
Score = mean z of the 20 strongest pole-space local maxima (vs scrambled nulls). Good settings: high for periodic
universes, low for the scrambled control. Run from repo root: python explore/gc_tuning.py -> results/greatcircle/tuning.*"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
exec(open(os.path.join(os.path.dirname(__file__), "greatcircle_sandbox.py")).read().split("MODELS = [")[0])
from gaia_sht.circles import CircleTransform
CT = CircleTransform(32, 64)
TRANS = {"counts": lambda c: c, "log": np.log1p, "binary": lambda c: (c > 0).astype(float)}
MODELS = {"control": (copies("torus", 120), True), "torus aligned": (copies("torus", 120), False),
          "torus tilted": (copies("torus", 120, rotA=30, rotB=20), False), "half-turn": (copies("torus", 120, twist=180), False)}
NN = 8
skies = {}
for name, (cps, scr) in MODELS.items():
    obs = observe(cps, scramble=np.random.default_rng(99) if scr else None)
    nulls = [observe(cps, scramble=np.random.default_rng(3000 + i)) for i in range(NN)]
    skies[name] = (obs, nulls)
rows = []
for tn, tf in TRANS.items():
    alm_cache = {n: (CT.alm(tf(o) - tf(o).mean()), [CT.alm(tf(x) - tf(x).mean()) for x in nl]) for n, (o, nl) in skies.items()}
    for sig in [1.5, 2.0, 3.0, 4.5]:
        K0 = CT.kernel(90, sig)
        for lmin in [0, 4, 8, 16]:
            K = K0.copy(); K[:lmin] = 0
            for n, (a, an) in alm_cache.items():
                h = CT.synth(K[:, None] * a); hn = np.array([CT.synth(K[:, None] * b) for b in an])
                z = (h - hn.mean(0)) / (hn.std(0) + 1e-9)
                _, pz = CT.peaks(z, 20)
                rows.append(dict(input=tn, sigma=sig, lmin=lmin, model=n, score=float(pz.mean())))
R = pd.DataFrame(rows); R.to_csv(f"{OUT}/tuning.csv", index=False)
P = R.pivot_table(index=["input", "sigma", "lmin"], columns="model", values="score")
P["periodic_mean"] = P[["torus aligned", "torus tilted", "half-turn"]].mean(1); P["contrast"] = P.periodic_mean - P.control
P = P.sort_values("contrast", ascending=False); P.round(2).to_csv(f"{OUT}/tuning_summary.csv")
print(P.round(2).head(12).to_string()); print("..."); print(P.round(2).tail(4).to_string())
fig, axs = plt.subplots(1, 3, figsize=(16, 4.2), dpi=110, sharey=True)
for ax, tn in zip(axs, TRANS):
    for lmin, c in zip([0, 4, 8, 16], ["#023047", "#219ebc", "#ffb703", "#fb8500"]):
        s = P.xs(tn, level="input").xs(lmin, level="lmin").sort_index()
        ax.plot(s.index, s.contrast, "o-", color=c, label=f"l_min = {lmin}")
    ax.set_title(f"input: {tn}"); ax.set_xlabel("band width σ [deg]"); ax.axhline(0, color="k", lw=.5)
axs[0].set_ylabel("periodic minus control (mean z of top-20 poles)"); axs[0].legend(fontsize=8)
plt.tight_layout(); plt.savefig(f"{OUT}/tuning.png")
