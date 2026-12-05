"""HR-diagram fly-out: raw HRD per 0.1-dex distance shell, three latitude panels. -> results/video/hrd_<rel>.mp4"""
import os, sys, subprocess; sys.path.insert(0, os.getcwd())
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
REL = os.environ.get("RELEASE", "dr3"); OUT = "results/video"; os.makedirs(OUT, exist_ok=True); W, H, FPS = 1280, 720, 30
d = pd.read_csv(f"data/{REL}/14_hrd_shells.csv.gz"); d["bt"] = np.minimum(d.btier, 2).astype(int)
C0, C1, M0, M1, L0, L1 = -17, 150, -40, 114, -10, 24   # bp_rp -0.5..4.5, M_G -6..17, parallax 0.1..250 mas
d = d[(d.cbin >= C0) & (d.cbin < C1) & (d.mbin >= M0) & (d.mbin < M1) & (d.lbin >= L0) & (d.lbin <= L1)]
CUBE = np.zeros((L1 - L0 + 1, 3, M1 - M0, C1 - C0))
np.add.at(CUBE, ((d.lbin - L0).astype(int), d.bt, (d.mbin - M0).astype(int), (d.cbin - C0).astype(int)), d.n)
REF = np.log10(CUBE.sum((0, 1)) + 1); REF = REF / REF.max()
ext = [C0/33, C1/33, M1/6.67, M0/6.67]; names = ["Galactic plane  |b| < 20°", "mid latitude  20–40°", "high latitude  |b| > 40°"]
fig = plt.figure(figsize=(W/100, H/100), dpi=100, facecolor="black"); axs = [fig.add_axes([0.05 + k*0.315, 0.1, 0.28, 0.73]) for k in range(3)]; ims = []
for k, ax in enumerate(axs):
    ax.set_facecolor("black"); ax.imshow(REF, extent=ext, aspect="auto", cmap="gray", vmin=0, vmax=4, alpha=1)
    ims.append(ax.imshow(np.zeros((M1 - M0, C1 - C0, 4)), extent=ext, aspect="auto", interpolation="nearest"))
    ax.set_title(names[k], color="#ccc", fontsize=11, pad=18); ax.tick_params(colors="#888", labelsize=8); [s.set_color("#444") for s in ax.spines.values()]
    ax.set_xlabel("BP − RP", color="#aaa"); ax.set_xlim(-0.5, 4.2); ax.set_ylim(17, -5)
axs[0].set_ylabel(r"$M_G$ (no extinction correction)", color="#aaa")
t1 = fig.text(0.5, 0.94, "", color="white", ha="center", fontsize=17, family="monospace")
fig.text(0.985, 0.015, f"Gaia {REL.upper()} · ESA/Gaia/DPAC · skyharmonics.org · parallax/error > 5, RUWE < 1.4 · grey = all shells", color="#666", ha="right", fontsize=8)
cnt_txt = [fig.text(0.05 + k*0.315 + 0.14, 0.875, "", color="#999", ha="center", fontsize=9) for k in range(3)]
cm = plt.get_cmap("inferno")
def render(t):
    i = (L1 - L0) - t; i0 = int(np.floor(i)); f = i - i0; i1 = min(i0 + 1, L1 - L0)
    for k in range(3):
        A = (1 - f)*CUBE[i0, k] + f*CUBE[i1, k]; v = np.log1p(A); top = max(np.percentile(v[v > 0], 99.5) if (v > 0).any() else 1, np.log1p(2))
        v = np.clip(v/top, 0, 1); rgba = cm(0.15 + 0.85*v); rgba[..., 3] = (A > 0.05)*np.clip(0.35 + v, 0, 1); ims[k].set_data(rgba)
        cnt_txt[k].set_text(f"{int(A.sum()):,} stars")
    plx = 10**((i + L0 + 0.5)/10); t1.set_text(f"parallax {plx:,.2f} mas   ·   distance ≈ {1000/plx:,.0f} pc")
    fig.canvas.draw(); return np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
if len(sys.argv) > 1 and sys.argv[1] == "test":
    from PIL import Image
    ims_ = [Image.fromarray(render(t)).resize((640, 360)) for t in (6, 14, 20, 26, 30, 33)]
    Wd = Image.new("RGB", (1280, 1080)); [Wd.paste(m, ((k % 2)*640, (k//2)*360)) for k, m in enumerate(ims_)]; Wd.save(f"{OUT}/hrd_contact.png"); sys.exit()
S = 0.7; N = L1 - L0; tmp = f"{OUT}/.hrd.tmp.mp4"
p = subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{W}x{H}", "-r", str(FPS), "-i", "-",
                      "-c:v", "libx264", "-preset", "veryfast", "-crf", "18", "-pix_fmt", "yuv420p", "-movflags", "+faststart", tmp], stdin=subprocess.PIPE)
fr = render(0)
for _ in range(FPS): p.stdin.write(fr.tobytes())
for k in range(int(N*S*FPS) + 1): fr = render(min(k/(S*FPS), N)); p.stdin.write(fr.tobytes())
for _ in range(2*FPS): p.stdin.write(fr.tobytes())
p.stdin.close(); assert p.wait() == 0; os.replace(tmp, f"{OUT}/hrd_{REL}.mp4"); print("done")
