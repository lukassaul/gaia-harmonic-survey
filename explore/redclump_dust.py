"""Red-clump 3D dust: mean E(BP-RP) per HEALPix-5 pixel per 0.2-dex distance shell. Panels + fly-out video + quasar template test."""
import os, sys, json, subprocess; sys.path.insert(0, os.getcwd())
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
import gaia_sht as g
OUT = "results/redclump"; os.makedirs(OUT, exist_ok=True); VID = "results/video"
d = pd.read_csv("data/dr3/15_redclump_l5.csv.gz"); S0, S1 = 12, 19
Nc = np.zeros((S1 - S0 + 1, 12288)); Ec = np.zeros_like(Nc); k = (d.dshell - S0).astype(int).values; ok = (k >= 0) & (k <= S1 - S0)
np.add.at(Nc, (k[ok], d.hpx5.astype(int).values[ok]), d.n.values[ok]); np.add.at(Ec, (k[ok], d.hpx5.astype(int).values[ok]), d.s_e.values[ok])
IW, IH = 1200, 600; x = np.linspace(-2*np.sqrt(2), 2*np.sqrt(2), IW); y = np.linspace(np.sqrt(2), -np.sqrt(2), IH); X, Y = np.meshgrid(x, y)
ins = X**2/8 + Y**2/2 <= 1; th = np.arcsin(np.clip(Y/np.sqrt(2), -1, 1)); bb = np.arcsin(np.clip((2*th+np.sin(2*th))/np.pi, -1, 1))
ll = -np.pi*X/(2*np.sqrt(2)*np.cos(th)+1e-12); ins &= np.abs(ll) <= np.pi
Vr = np.stack([np.cos(bb)*np.cos(ll), np.cos(bb)*np.sin(ll), np.sin(bb)], -1)[ins] @ g.R_ICRS2GAL
t5, p5 = g.nest2ang(32, np.arange(12288)); L5 = cKDTree(g.ang2vec(t5, p5)).query(Vr)[1]
cmap = plt.get_cmap("inferno").copy(); cmap.set_bad("#101018")
def emap(i, f=0.0, nmin=3):
    j = min(i + 1, S1 - S0); n = (1 - f)*Nc[i] + f*Nc[j]; e = (1 - f)*Ec[i] + f*Ec[j]; m = np.where(n >= nmin, e/np.maximum(n, 1e-9), np.nan)
    img = np.full((IH, IW), np.nan); img[ins] = m[L5]; return img, n
# panels
fig, axs = plt.subplots(3, 3, figsize=(18, 10), dpi=100)
for i, ax in enumerate(axs.flat[:S1 - S0 + 1]):
    img, n = emap(i); h = ax.imshow(img, cmap=cmap, vmin=0, vmax=1.5); ax.axis("off")
    ax.set_title(f"{10**((i+S0)/5)/1000:.2f}–{10**((i+S0+1)/5)/1000:.2f} kpc · {int(n.sum()):,} red-clump stars", fontsize=10)
axs.flat[-1].axis("off"); plt.colorbar(h, ax=axs.flat[-1], fraction=.5, label="mean E(BP−RP) of red-clump stars [mag]")
fig.suptitle("Gaia DR3 reddened red clump: dust in front of each distance shell"); plt.tight_layout(); plt.savefig(f"{OUT}/redclump_shells.png"); plt.close()
# video
W, H, FPS = 1280, 720, 30
fig = plt.figure(figsize=(W/100, H/100), dpi=100, facecolor="black"); ax = fig.add_axes([(W-IW)/2/W, 0.1, IW/W, IH/H*0.95]); ax.axis("off")
im = ax.imshow(np.full((IH, IW), np.nan), cmap=cmap, vmin=0, vmax=1.5, interpolation="nearest")
cax = fig.add_axes([0.3, 0.05, 0.4, 0.018]); cb = plt.colorbar(im, cax=cax, orientation="horizontal"); cb.set_label("E(BP−RP) in front of the shell [mag]", color="#aaa", fontsize=9); cax.tick_params(colors="#aaa", labelsize=8)
t1 = fig.text(0.5, 0.955, "", color="white", ha="center", fontsize=17, family="monospace")
fig.text(0.985, 0.975, "Gaia DR3 · ESA/Gaia/DPAC · skyharmonics.org · reddened red clump", color="#666", ha="right", fontsize=9)
def render(t):
    i = int(np.floor(t)); f = t - i; img, n = emap(min(i, S1 - S0), f if i < S1 - S0 else 0); im.set_data(img)
    dist = 10**((t + S0 + 0.5)/5); t1.set_text(f"distance ≈ {dist:,.0f} pc   ·   {int(n.sum()):,} red-clump stars"); fig.canvas.draw(); return np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
Sd = 2.5; N = S1 - S0; tmp = f"{VID}/.dust.tmp.mp4"
p = subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{W}x{H}", "-r", str(FPS), "-i", "-",
                      "-c:v", "libx264", "-preset", "veryfast", "-crf", "18", "-pix_fmt", "yuv420p", "-movflags", "+faststart", tmp], stdin=subprocess.PIPE)
fr = render(0)
for _ in range(FPS): p.stdin.write(fr.tobytes())
for kk in range(int(N*Sd*FPS) + 1): fr = render(min(kk/(Sd*FPS), N)); p.stdin.write(fr.tobytes())
for _ in range(2*FPS): p.stdin.write(fr.tobytes())
p.stdin.close(); assert p.wait() == 0; os.replace(tmp, f"{VID}/dust_dr3.mp4")
# quasar dipole with red-clump reddening template (shell 2.5-4 kpc, filled with all-shell mean where empty)
exec(open("explore/qso_cmb.py").read().split("c_obs, d_obs = spectrum(n)")[0].split("q = pd.read_csv")[0])
Nall, Eall = Nc[3:].sum(0), Ec[3:].sum(0); E5 = np.where(Nall >= 3, Eall/np.maximum(Nall, 1), np.nan); E5 = np.where(np.isnan(E5), np.nanmedian(E5), E5); E4 = E5.reshape(-1, 4).mean(1)
q = pd.read_csv("data/dr3/05c_qsocand_astro_l4.csv.gz"); s = q[(q.lab_joint.astype(str).str.strip() == "quasar") & (q.gmag < 20) & (q.ptier < 1)]
cnt = np.bincount(s.hpx4.astype(int), weights=s.n, minlength=3072); dq = cnt[mask]/cnt[mask].mean() - 1; Vm = V[mask] @ g.R_ICRS2GAL.T
cmbv = lb2v(264.0, 48.3); res = []
for lab, T in [("none", []), ("RC reddening", [E4[mask]]), ("RC reddening + squared", [E4[mask], E4[mask]**2])]:
    c, *_ = np.linalg.lstsq(np.c_[np.ones(dq.size), Vm, *T], dq, rcond=None); dv = c[1:4]; A = np.linalg.norm(dv); tt, pp = g.vec2ang(dv/A)
    res.append(dict(template=lab, D=round(float(A), 4), dir_lb=[round(float(np.rad2deg(pp) % 360)), round(float(90 - np.rad2deg(tt)))], ang_cmb=round(float(np.rad2deg(np.arccos(np.clip(dv/A @ cmbv, -1, 1)))))))
out = dict(corr_quasar_vs_RC_reddening=round(float(np.corrcoef(dq, E4[mask])[0, 1]), 2), quasar_dipole=res)
json.dump(out, open(f"{OUT}/summary.json", "w"), indent=1); print(json.dumps(out, indent=1))
