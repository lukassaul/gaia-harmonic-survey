"""Colour-sweep video: each frame = all-sky map of stars in a 0.05 mag BP-RP slice, blue -> red.
Brightness = star count (log, per-frame stretch); hue = mean parallax (near = gold, far = violet).
python explore/colour_video.py [test] -> results/video/colour_<rel>.mp4"""
import os, sys, subprocess; sys.path.insert(0, os.getcwd())
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.spatial import cKDTree
import gaia_sht as g
REL = os.environ.get("RELEASE", "dr3"); OUT = "results/video"; os.makedirs(OUT, exist_ok=True)
W, H, FPS = 1280, 720, 30; IW, IH = 1200, 600
x = np.linspace(-2*np.sqrt(2), 2*np.sqrt(2), IW); y = np.linspace(np.sqrt(2), -np.sqrt(2), IH); X, Y = np.meshgrid(x, y)
inside = X**2/8 + Y**2/2 <= 1; th = np.arcsin(np.clip(Y/np.sqrt(2), -1, 1))
b = np.arcsin(np.clip((2*th + np.sin(2*th))/np.pi, -1, 1)); l = -np.pi*X/(2*np.sqrt(2)*np.cos(th) + 1e-12); inside &= np.abs(l) <= np.pi
Vi = np.stack([np.cos(b)*np.cos(l), np.cos(b)*np.sin(l), np.sin(b)], -1)[inside] @ g.R_ICRS2GAL
t5, p5 = g.nest2ang(32, np.arange(12288)); L5 = cKDTree(g.ang2vec(t5, p5)).query(Vi)[1]
d = pd.read_csv(f"data/{REL}/10_colour_slices_l5.csv.gz"); CB = (-12, 99); NB = CB[1] - CB[0] + 1
def cube(w):
    M = np.zeros((NB, 12288)); k = d.cbin.astype(int).values - CB[0]; ok = (k >= 0) & (k < NB)
    np.add.at(M, (k[ok], d.hpx5.astype(int).values[ok]), d[w].fillna(0).values[ok]); return M
N, SP, NP = cube("n"), cube("s_plx"), cube("n_plx")
hue = LinearSegmentedColormap.from_list("dist", ["#6a3dff", "#3fa7ff", "#e8f4ff", "#ffd27a", "#ff9a3c"])  # far -> near
star = LinearSegmentedColormap.from_list("star", ["#9bb0ff", "#cad7ff", "#fff4ea", "#ffd2a1", "#ffa060", "#ff6030"])
def frame(t):
    i0 = int(np.floor(t)); f = t - i0; i1 = min(i0 + 1, NB - 1)
    n = (1 - f)*N[i0] + f*N[i1]; plx = ((1 - f)*SP[i0] + f*SP[i1]) / np.maximum((1 - f)*NP[i0] + f*NP[i1], 1e-9)
    v = np.log1p(n); top = np.percentile(v[v > 0], 99.7); v = np.clip(v/top, 0, 1)
    h = np.clip((np.log10(np.clip(plx, 0.05, 20)) + 1.0)/1.6, 0, 1)            # 0.1 mas -> 0, ~4 mas -> 1
    rgb = hue(h)[:, :3] * v[:, None]**0.85; img = np.zeros((IH, IW, 3)); img[inside] = rgb[L5]
    c = (t + CB[0] + 0.5)/20; return img, c, int(n.sum())
fig = plt.figure(figsize=(W/100, H/100), dpi=100, facecolor="black"); ax = fig.add_axes([(W-IW)/2/W, 0.115, IW/W, IH/H*0.93]); ax.axis("off")
im = ax.imshow(np.zeros((IH, IW, 3)), interpolation="nearest")
cax = fig.add_axes([0.25, 0.055, 0.5, 0.018]); cax.imshow(np.linspace(0, 1, 256)[None], cmap=star, aspect="auto", extent=[-0.6, 5, 0, 1])
cax.set_yticks([]); cax.tick_params(colors="#aaa", labelsize=8); [s.set_visible(False) for s in cax.spines.values()]
mark = cax.axvline(0, color="white", lw=2.5)
hax = fig.add_axes([0.80, 0.055, 0.15, 0.018]); hax.imshow(np.linspace(0, 1, 256)[None], cmap=hue, aspect="auto"); hax.set_xticks([0, 255]); hax.set_xticklabels(["far", "near"]); hax.set_yticks([])
hax.tick_params(colors="#aaa", labelsize=8); [s.set_visible(False) for s in hax.spines.values()]
t1 = fig.text(0.5, 0.955, "", color="white", ha="center", fontsize=17, family="monospace"); t2 = fig.text(0.25, 0.015, "colour  BP − RP  (blue → red)", color="#888", fontsize=9)
fig.text(0.985, 0.975, f"Gaia {REL.upper()} · ESA/Gaia/DPAC · skyharmonics.org", color="#666", ha="right", fontsize=9)
def render(t):
    img, c, n = frame(t); im.set_data(img); mark.set_xdata([c, c]); t1.set_text(f"BP − RP = {c:+.2f}   ·   {n:,} stars in this slice")
    fig.canvas.draw(); return np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
if len(sys.argv) > 1 and sys.argv[1] == "test":
    from PIL import Image
    ims = [Image.fromarray(render(t)).resize((640, 360)) for t in (2, 18, 30, 48, 70, 100)]
    Wd = Image.new("RGB", (1280, 1080)); [Wd.paste(m, ((k % 2)*640, (k//2)*360)) for k, m in enumerate(ims)]; Wd.save(f"{OUT}/colour_contact.png"); sys.exit()
S = 0.25; tmp = f"{OUT}/.colour.tmp.mp4"
p = subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{W}x{H}", "-r", str(FPS), "-i", "-",
                      "-c:v", "libx264", "-preset", "veryfast", "-crf", "18", "-pix_fmt", "yuv420p", "-movflags", "+faststart", tmp], stdin=subprocess.PIPE)
fr = render(0)
for _ in range(FPS): p.stdin.write(fr.tobytes())
for k in range(int((NB - 1)*S*FPS) + 1): fr = render(min(k/(S*FPS), NB - 1)); p.stdin.write(fr.tobytes())
for _ in range(2*FPS): p.stdin.write(fr.tobytes())
p.stdin.close(); assert p.wait() == 0; os.replace(tmp, f"{OUT}/colour_{REL}.mp4"); print("done")
