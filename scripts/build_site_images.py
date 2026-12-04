"""Make web-sized copies of result figures for the GitHub Pages site (docs/). Run from repo root."""
import os, glob
from PIL import Image
HL = {  # highlight id: (source, crop_top_fraction or None)
 "templates": ("results/pass1/01_templates_galactic.png", None),
 "shared": ("results/battery/components.png", None),
 "odd": ("results/oddatlas/components.png", None),
 "sagittarius": ("results/sagittarius/sagittarius.png", None),
 "apex": ("results/oddatlas/vectors.png", None),
 "rings": ("results/battery/zoom_mid_G18-20_excess_noise.png", None),
 "quasar": ("results/pass2/a_qso_vsh_vs_noise.png", None),
 "colours": ("results/starhist/bp_rp.png", None),
 "pm": ("results/battery/sheets/mean_PM.png", 3 / 21),
}
def save(im, path, width, q=82):
    im = im.convert("RGB")
    if im.width > width: im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    im.save(path, "JPEG", quality=q, optimize=True, progressive=True)
for k, (src, crop) in HL.items():
    im = Image.open(src)
    if crop: im = im.crop((0, 0, im.width, int(im.height * crop)))
    save(im, f"docs/img/hl/{k}.jpg", 1600)
GAL = sorted(glob.glob("results/battery/sheets/*.png")) + sorted(glob.glob("results/oddatlas/sheets/*.png")) + \
      sorted(glob.glob("results/histograms/*.png")) + sorted(glob.glob("results/starhist/*.png")) + \
      ["results/pass1/02_scalar_spectra.png", "results/pass1/04_kinematic_residuals.png", "results/pass1/05_residual_vsh.png",
       "results/pass2/b_star_residual_vsh_vs_noise.png", "results/battery/corr_raw.png", "results/battery/corr_res5.png"]
for src in GAL:
    im = Image.open(src)
    if im.height > 1.2 * im.width: im = im.crop((0, 0, im.width, int(im.width * 0.75)))
    name = src.replace("results/", "").replace("/", "__").replace(".png", ".jpg")
    save(im, f"docs/img/th/{name}", 520, 78)
print(len(HL), "highlights,", len(GAL), "thumbnails")
for s in GAL: print(s)

# full-resolution copies served from Pages itself (raw.githubusercontent.com is often unreachable from mainland China)
os.makedirs("docs/img/full", exist_ok=True)
for src in list(dict.fromkeys([v[0] for v in HL.values()] + GAL)):
    name = src.replace("results/", "").replace("/", "__").replace(".png", ".jpg")
    save(Image.open(src), f"docs/img/full/{name}", 2400, 88)

# gallery data for the page
ZH = {"log_density": "恒星密度（对数）", "mean_G": "平均 G 星等", "mean_BP-RP": "平均 BP−RP 颜色", "mean_parallax": "平均视差",
      "PM_dispersion": "自行弥散", "PM_kurtosis": "自行峰度", "mean_RUWE": "平均 RUWE", "mean_excess_noise": "平均天测超额噪声",
      "scanning_law_obssrc": "扫描规律（每源观测次数）", "mean_PM": "平均自行", "parallax": "视差", "plx_snr": "视差信噪比",
      "pmra": "赤经方向自行", "pmdec": "赤纬方向自行", "gmag": "G 星等", "bp_rp": "BP−RP 颜色", "log_ruwe": "log RUWE",
      "excess_noise": "天测超额噪声", "nobs": "观测次数", "02_scalar_spectra": "标量功率谱及其与扫描规律的相关",
      "04_kinematic_residuals": "扣除太阳运动与 Oort 模型后的自行残差", "05_residual_vsh": "运动学残差的矢量球谐功率",
      "b_star_residual_vsh_vs_noise": "恒星运动学残差功率与噪声比较", "corr_raw": "所有天图之间的相关矩阵（原始）",
      "corr_res5": "所有天图之间的相关矩阵（扣除共享模式后）"}
EN = {"02_scalar_spectra": "Scalar spectra and correlation with the scanning law", "04_kinematic_residuals": "Proper-motion residuals after Sun + Oort model",
      "05_residual_vsh": "Vector-harmonic power of kinematic residuals", "b_star_residual_vsh_vs_noise": "Stellar kinematic residual power vs noise",
      "corr_raw": "Correlation matrix of all maps (raw)", "corr_res5": "Correlation matrix of all maps (shared modes removed)"}
SEC = {"battery__sheets": ("原始与残差天图", "Raw & residual maps"), "oddatlas__sheets": ("奇宇称部分（不受扫描影响）", "Odd part (scanning-free)"),
       "histograms": ("像素值直方图", "Pixel-value histograms"), "starhist": ("单星分布", "Per-star distributions"),
       "pass1": ("概览", "Overview"), "pass2": ("概览", "Overview"), "battery": ("概览", "Overview")}
import json
items = []
for src in GAL:
    name = src.replace("results/", "").replace("/", "__").replace(".png", ".jpg")
    key = os.path.basename(src)[:-4]; sec = name.rsplit("__", 1)[0]
    zs, es = SEC[sec]
    items.append(dict(th=f"img/th/{name}", full=f"img/full/{name}", sec_zh=zs, sec_en=es,
                      zh=ZH.get(key, key), en=EN.get(key, key.replace("_", " "))))
open("docs/gallery.js", "w", encoding="utf-8").write("const GALLERY = " + json.dumps(items, ensure_ascii=False, indent=0) + ";\n")
