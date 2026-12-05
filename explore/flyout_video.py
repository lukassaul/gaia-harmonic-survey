"""Parallax fly-out video: Act 1 distance shells (parallax/error > 5), Act 2 normalised-parallax shells (noise regime).
python explore/flyout_video.py [test]  -> results/video/flyout_dr3.mp4"""
import os, sys, subprocess; sys.path.insert(0, os.getcwd())
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
import gaia_sht as g
REL = os.environ.get("RELEASE", "dr3"); OUT = "results/video"; os.makedirs(OUT, exist_ok=True)
W, H, FPS = 1280, 720, 30; IW, IH = 1200, 600
# Mollweide raster (Galactic, l=0 centre, l increasing to the left) -> nearest HEALPix pixel
x = np.linspace(-2*np.sqrt(2), 2*np.sqrt(2), IW); y = np.linspace(np.sqrt(2), -np.sqrt(2), IH); X, Y = np.meshgrid(x, y)
inside = X**2/8 + Y**2/2 <= 1; th = np.arcsin(np.clip(Y/np.sqrt(2), -1, 1))
b = np.arcsin(np.clip((2*th + np.sin(2*th))/np.pi, -1, 1)); l = -np.pi*X/(2*np.sqrt(2)*np.cos(th) + 1e-12)
inside &= np.abs(l) <= np.pi
Vg = np.stack([np.cos(b)*np.cos(l), np.cos(b)*np.sin(l), np.sin(b)], -1)[inside]; Vi = Vg @ g.R_ICRS2GAL
def lut(level):
    ns = 2**level; t, p = g.nest2ang(ns, np.arange(12*ns*ns)); return cKDTree(g.ang2vec(t, p)).query(Vi)[1]
L6, L5 = lut(6), lut(5)
SH = os.environ.get("SHELLS", "09a_shells_l6"); TAG = "" if SH == "09a_shells_l6" else "_clean"
a = pd.read_csv(f"data/{REL}/{SH}.csv.gz"); z = pd.read_csv(f"data/{REL}/09b_zshells_l5.csv.gz")
def cube(df, key, pix, npix, lo, hi, w="n"):
    k = (df[key].astype(int) - lo).values; ok = (k >= 0) & (k <= hi - lo); M = np.zeros((hi - lo + 1, npix))
    np.add.at(M, (k[ok], df[pix].astype(int).values[ok]), df[w].values[ok]); return M
LB = (-20, 52); NC = cube(a, "lbin", "hpx6", 49152, *LB); SC = cube(a.fillna(0), "lbin", "hpx6", 49152, *LB, "s_c"); CC = cube(a.fillna(0), "lbin", "hpx6", 49152, *LB, "n_c")
ZB = (-12, 11); ZC = cube(z, "zbin", "hpx5", 12288, *ZB); ZC = ZC / np.maximum(ZC.sum(0), 1)   # fraction of each pixel's stars at this z
cmap = plt.get_cmap("RdYlBu_r")
def frame_act1(t):  # t: continuous shell index from the near end
    i = LB[1] - LB[0] - t; i0 = int(np.floor(i)); f = i - i0; i1 = min(i0 + 1, NC.shape[0] - 1)
    n = (1 - f)*NC[i0] + f*NC[i1]; c = ((1 - f)*SC[i0] + f*SC[i1]) / np.maximum((1 - f)*CC[i0] + f*CC[i1], 1e-9)
    v = np.log1p(n); top = max(np.percentile(v[v > 0], 99.7) if (v > 0).any() else 1, np.log1p(1.0)); v = np.clip(v/top, 0, 1)
    rgb = cmap(np.clip((c - 0.6)/1.8, 0, 1))[:, :3] * v[:, None]**0.8
    img = np.zeros((IH, IW, 3)); img[inside] = rgb[L6]; plx = 10**((i + LB[0] + 0.5)/20)
    return img, f"parallax {plx:,.2f} mas   ·   distance ≈ {1000/plx:,.0f} pc", f"{int(n.sum()):,} stars in this shell   (parallax/error > 5{', RUWE < 1.4' if TAG else ''})"
def frame_act2(t):
    i = ZB[1] - ZB[0] - t; i0 = int(np.floor(i)); f = i - i0; i1 = min(i0 + 1, ZC.shape[0] - 1); n = (1 - f)*ZC[i0] + f*ZC[i1]
    nz = n > 0; v = np.zeros_like(n); lv = np.log(n[nz]); lo, hi = np.percentile(lv, [1, 99.5]); v[nz] = 0.2 + 0.8*np.clip((lv - lo)/(hi - lo + 1e-9), 0, 1)
    img = np.zeros((IH, IW, 3)); img[inside] = plt.get_cmap("bone")(v)[:, :3][L5]; zz = (i + ZB[0] + 0.5)/2
    return img, f"fraction of stars at  z = parallax / error ≈ {zz:+.2f}", "beyond measurable distance: what remains is instrument noise" if zz < 3 else "signal fading into noise"
fig = plt.figure(figsize=(W/100, H/100), dpi=100, facecolor="black"); ax = fig.add_axes([(W-IW)/2/W, 0.1, IW/W, IH/H*0.95]); ax.axis("off")
im = ax.imshow(np.zeros((IH, IW, 3)), interpolation="nearest")
t1 = fig.text(0.5, 0.955, "", color="white", ha="center", fontsize=17, family="monospace"); t2 = fig.text(0.5, 0.045, "", color="#aaa", ha="center", fontsize=12)
fig.text(0.985, 0.012, f"Gaia {REL.upper()} · ESA/Gaia/DPAC · skyharmonics.org", color="#666", ha="right", fontsize=9)
def render(img, s1, s2):
    im.set_data(img); t1.set_text(s1); t2.set_text(s2); fig.canvas.draw(); return np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
if len(sys.argv) > 1 and sys.argv[1] == "test":
    for k, (fn, t) in enumerate([(frame_act1, 2), (frame_act1, 25), (frame_act1, 45), (frame_act1, 68), (frame_act2, 4), (frame_act2, 20)]):
        plt.imsave(f"{OUT}/test_{k}.png", render(*fn(t))); 
    sys.exit()
def encode(name, frames):
    tmp = f"{OUT}/.{name}.tmp.mp4"
    p = subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{W}x{H}", "-r", str(FPS), "-i", "-",
                          "-c:v", "libx264", "-preset", "veryfast", "-crf", "18", "-pix_fmt", "yuv420p", tmp], stdin=subprocess.PIPE)
    for fr in frames: p.stdin.write(fr.tobytes())
    p.stdin.close(); assert p.wait() == 0; os.replace(tmp, f"{OUT}/{name}.mp4")
N1 = LB[1] - LB[0]; S1 = 0.4; N2 = ZB[1] - ZB[0]; S2 = 0.4
def act1():
    for _ in range(FPS): yield render(*frame_act1(0))
    for k in range(int(N1*S1*FPS)): yield render(*frame_act1(k/(S1*FPS)))
    last = render(*frame_act1(N1))
    for _ in range(FPS): yield last
def act2():
    for k in range(int(N2*S2*FPS) + 1): yield render(*frame_act2(min(k/(S2*FPS), N2)))
    last = render(*frame_act2(N2))
    for _ in range(2*FPS): yield last
encode("act1", act1()); encode("act2", act2())
open(f"{OUT}/list.txt", "w").write("file 'act1.mp4'\nfile 'act2.mp4'\n")
subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", f"{OUT}/list.txt", "-c", "copy", f"{OUT}/.tmp_full.mp4"], check=True)
os.replace(f"{OUT}/.tmp_full.mp4", f"{OUT}/flyout_{REL}{TAG}.mp4"); print("done", f"{OUT}/flyout_{REL}{TAG}.mp4")
