"""Worked example: the 'southward jet' in far G>20 | mean BP-RP is the Sagittarius dwarf galaxy.
Run after battery.py: python explore/sagittarius.py -> results/sagittarius/sagittarius.png"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import gaia_sht as g
exec(open(os.path.join(os.path.dirname(__file__), "_sht32.py")).read())
os.makedirs("results/sagittarius", exist_ok=True)
d = np.load("results/battery/maps_scalar.npz", allow_pickle=True); names = list(d["names"])
c = d["raw"][:, names.index("far G>20 | mean BP-RP")].astype(float)
V3 = g.ang2vec(TH, PH); GT, GP = g.vec2ang(V3 @ g.R_ICRS2GAL.T); L = np.rad2deg(GP); L = np.where(L > 180, L - 360, L); B = 90 - np.rad2deg(GT)
s = pd.read_csv("data/dr3/02c_far.csv.gz"); s = s[s.gbin >= 10]
a = s.groupby(s.hpx5.astype(int))[["n", "s_ra", "s_de"]].sum()
th, ph = g.nest2ang(32, a.index.values); gt, gp = g.vec2ang(g.ang2vec(th, ph) @ g.R_ICRS2GAL.T)
la = np.rad2deg(gp); la = np.where(la > 180, la - 360, la); ba = 90 - np.rad2deg(gt)
def box(l0, l1, b0, b1):
    m = (la >= l0) & (la <= l1) & (ba >= b0) & (ba <= b1); n = a.n[m].sum(); return a.s_ra[m].sum() / n, a.s_de[m].sum() / n
fields = {"strip l 4..9": box(4, 9, -25, -17), "west l -9..-4": box(-9, -4, -25, -17), "east l 12..17": box(12, 17, -25, -17)}
fig = plt.figure(figsize=(15, 6), dpi=110); fig.patch.set_facecolor("#0b0d12")
ax = fig.add_axes([0.04, 0.1, 0.55, 0.8]); sel = (np.abs(L) < 40) & (B < 5) & (B > -45) & np.isfinite(c)
ax.scatter(L[sel], B[sel], c=c[sel], s=28, marker="s", cmap="RdYlBu_r", vmin=np.nanpercentile(c, 2), vmax=np.nanpercentile(c, 98))
ax.add_patch(plt.Rectangle((4, -25), 5, 8, fill=False, ec="w", lw=1.5)); ax.plot(5.6, -14.1, "w+", ms=14, mew=2)
ax.text(-1, -12.5, "Sgr dSph core (M54)", color="w", fontsize=10); ax.invert_xaxis()
ax.set_xlabel("l [deg]", color="w"); ax.set_ylabel("b [deg]", color="w"); ax.tick_params(colors="w"); ax.set_facecolor("#0b0d12")
ax.set_title("far, G>20 | mean BP-RP (robust z): blue strip south of the bulge", color="w")
ax2 = fig.add_axes([0.68, 0.15, 0.29, 0.7]); ax2.set_facecolor("#0b0d12")
for (k, (ra, de)), col in zip(fields.items(), ["#ffd166", "#8ecae6", "#8ecae6"]):
    ax2.plot(ra, de, "o", ms=11, color=col); ax2.annotate(k, (ra, de), textcoords="offset points", xytext=(8, 6), color="w", fontsize=9)
ax2.plot(-2.69, -1.36, "*", ms=16, color="#ef476f"); ax2.annotate("Sagittarius dwarf", (-2.69, -1.36), textcoords="offset points", xytext=(8, -12), color="w", fontsize=9)
f = fields["strip l 4..9"]; fld = np.mean([fields["west l -9..-4"], fields["east l 12..17"]], 0)
ax2.annotate("", xy=f, xytext=fld, arrowprops=dict(arrowstyle="->", color="w"))
ax2.set_xlabel(r"mean $\mu_{\alpha*}$ [mas/yr]", color="w"); ax2.set_ylabel(r"mean $\mu_\delta$ [mas/yr]", color="w"); ax2.tick_params(colors="w")
ax2.set_xlim(-3.0, -0.4); ax2.set_title("strip motion pulled toward Sgr: ~30% members", color="w", fontsize=10)
plt.savefig("results/sagittarius/sagittarius.png", facecolor=fig.get_facecolor())
