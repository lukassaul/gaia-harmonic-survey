"""Pole-space (great-circle) analysis of HR-diagram populations: 8 physical segments + every well-populated HR box.
Field = log(1+n) with the |b| latitude profile removed (2-deg bins), masked/apodized; detector & AAFT calibration as gc_battery.py.
-> results/greatcircle/hrd_scores.csv, hrd_polemaps.png"""
import os, sys; sys.path.insert(0, os.getcwd())
exec(open("explore/gc_battery.py").read().split('d = np.load("results/battery/maps_scalar.npz"')[0])
Vg = V @ g.R_ICRS2GAL.T; gt, gp = g.vec2ang(Vg); GL, GB = np.rad2deg(gp) % 360, 90 - np.rad2deg(gt)
h = pd.read_csv("data/dr3/16_hrd_sky_l5.csv.gz").dropna(); h[["cbin", "mbin", "hpx5"]] = h[["cbin", "mbin", "hpx5"]].astype(int)
SEG = {"OB / bright blue (BP-RP<0, M_G<2)": lambda c, m: (c <= -1) & (m <= 1),
       "A-type / BHB (0-0.25, M_G 0-3)": lambda c, m: (c == 0) & (m >= 0) & (m <= 2),
       "turnoff (0.25-1.0, M_G 2-5)": lambda c, m: (c >= 1) & (c <= 3) & (m >= 2) & (m <= 4),
       "G/K dwarfs (0.75-1.75, M_G 5-9)": lambda c, m: (c >= 3) & (c <= 6) & (m >= 5) & (m <= 8),
       "M dwarfs (>2.0, M_G>9)": lambda c, m: (c >= 8) & (m >= 9),
       "white dwarfs (<1.0, M_G>10)": lambda c, m: (c <= 3) & (m >= 10),
       "red clump (1.0-1.5, M_G 0-1)": lambda c, m: (c >= 4) & (c <= 5) & (m == 0),
       "upper giants (>1.25, M_G<0)": lambda c, m: (c >= 5) & (m <= -1)}
maps = {k: np.bincount(h.hpx5[f(h.cbin, h.mbin)], weights=h.n[f(h.cbin, h.mbin)], minlength=12288) for k, f in SEG.items()}
tot = h.groupby(["cbin", "mbin"]).n.sum()
for (c, m), N in tot.items():
    if N >= 30000: s = h[(h.cbin == c) & (h.mbin == m)]; maps[f"box BP-RP {c/4:.2f}-{(c+1)/4:.2f}, M_G {m}-{m+1}"] = np.bincount(s.hpx5, weights=s.n, minlength=12288)
bb = np.minimum((np.abs(GB) // 2).astype(int), 44)
def prep(n):
    f = np.log1p(n); prof = np.bincount(bb, weights=f * (W > 0), minlength=45) / np.maximum(np.bincount(bb, weights=(W > 0).astype(float), minlength=45), 1)
    f = f - prof[bb]; return W * (f - np.sum(W * f) / W.sum())
GP = np.array([0, 0, 1.0])
rng = np.random.default_rng(16); NN = 30; rows = []; keep = {}
for nm, n in maps.items():
    f = prep(n); a = S.alm(f); hh = S.synth(K[:, None] * a)
    hn = np.array([S.synth(K[:, None] * S.alm(aaft(a, f, W, rng))) for _ in range(NN)]); z = (hh - hn.mean(0)) / (hn.std(0) + 1e-12)
    loo = [top20((hn[i] - np.delete(hn, i, 0).mean(0)) / (np.delete(hn, i, 0).std(0) + 1e-12)) for i in range(NN)]
    sig = (top20(z) - np.mean(loo)) / np.std(loo); j = np.argmax(z); ang = np.rad2deg(np.arccos(abs(Vg[j] @ GP)))
    rows.append(dict(map=nm, N=int(n.sum()), sig=round(sig, 2), max_z=round(float(z.max()), 1), peak_pole_lb=[round(GL[j]), round(GB[j])], peak_angle_from_gal_pole=round(ang, 1)))
    keep[nm] = z; print(rows[-1])
R = pd.DataFrame(rows).sort_values("sig", ascending=False); R.to_csv(f"{OUT}/hrd_scores.csv", index=False)
# pole maps for the 8 segments
IW, IH = 600, 300; x = np.linspace(-2*np.sqrt(2), 2*np.sqrt(2), IW); y = np.linspace(np.sqrt(2), -np.sqrt(2), IH); X, Y = np.meshgrid(x, y)
ins = X**2/8 + Y**2/2 <= 1; th = np.arcsin(np.clip(Y/np.sqrt(2), -1, 1)); b_ = np.arcsin(np.clip((2*th+np.sin(2*th))/np.pi, -1, 1)); l_ = -np.pi*X/(2*np.sqrt(2)*np.cos(th)+1e-12); ins &= np.abs(l_) <= np.pi
Vr = np.stack([np.cos(b_)*np.cos(l_), np.cos(b_)*np.sin(l_), np.sin(b_)], -1)[ins]; LUT = cKDTree(Vg).query(Vr)[1]
fig, axs = plt.subplots(4, 2, figsize=(13, 13), dpi=100)
for ax, nm in zip(axs.flat, SEG):
    img = np.full((IH, IW), np.nan); img[ins] = keep[nm][LUT]; im = ax.imshow(img, cmap="RdBu_r", vmin=-5, vmax=5); ax.axis("off")
    r = R[R["map"] == nm].iloc[0]; ax.set_title(f"{nm}\nsig {r.sig:.1f}, max z {r.max_z}, peak pole (l,b)={tuple(r.peak_pole_lb)}", fontsize=9)
fig.suptitle("Pole space (Galactic coords): z of great-circle response; a ring in the sky is a peak here"); plt.tight_layout(); plt.savefig(f"{OUT}/hrd_polemaps.png")
print(R.head(15).to_string(index=False)); print("median sig all:", R.sig.median())
