# 图表投稿包：统一 300 DPI，组装多面板图（Fig4 三联火山图、Fig9 HPA 面板）
import os
from PIL import Image, ImageDraw, ImageFont
import matplotlib

BASE = r"D:/投稿/双热点基因/双热点基因"
SRC = os.path.join(BASE, "figures")
OUT = os.path.join(BASE, "submission_figures")
os.makedirs(OUT, exist_ok=True)

FONT_PATH = os.path.join(os.path.dirname(matplotlib.__file__),
                         "mpl-data", "fonts", "ttf", "DejaVuSans-Bold.ttf")
font_big = ImageFont.truetype(FONT_PATH, 72)      # 面板字母
font_gene = ImageFont.truetype(FONT_PATH, 56)     # 基因名

def save300(img, name):
    p = os.path.join(OUT, name)
    img.save(p, dpi=(300, 300))
    print(f"{name:32s} {img.size[0]}x{img.size[1]}")

# --- Fig 1-3、5-8：重编码为 300 dpi（像素不动，只改元数据） ---
mapping = [
    ("fig1_flowchart.png", "Fig1_study_design.png"),
    ("fig2_km_rcs.png", "Fig2_AL_mortality_KM_RCS.png"),
    ("fig3_mediators.png", "Fig3_mediator_profile.png"),
    ("fig_geo_external_validation.png", "Fig5_signature_validation.png"),
    ("fig_sc_signature_celltypes.png", "Fig6_singlecell_localisation.png"),
    ("fig_cismr_forest.png", "Fig7_cisMR_forest.png"),
    ("fig_lincs_drugs.png", "Fig8_LINCS_repositioning.png"),
]
for src, dst in mapping:
    save300(Image.open(os.path.join(SRC, src)), dst)

# --- Fig 4：三联火山图（A=GSE96804, B=GSE30122肾小球, C=GSE30122小管间质） ---
im_a = Image.open(os.path.join(SRC, "fig_geo_volcano_gse96804.png"))      # 1400x1100
im_bc = Image.open(os.path.join(SRC, "fig_geo_volcano_gse30122.png"))     # 2600x1100, 1x2
half = im_bc.size[0] // 2
im_b = im_bc.crop((0, 0, half, im_bc.size[1]))
im_c = im_bc.crop((half, 0, im_bc.size[0], im_bc.size[1]))
H = max(im_a.size[1], im_b.size[1], im_c.size[1]) + 100  # 顶部留标签带
W = im_a.size[0] + im_b.size[0] + im_c.size[0]
canvas = Image.new("RGB", (W, H), "white")
x = 0
for letter, im in [("A", im_a), ("B", im_b), ("C", im_c)]:
    canvas.paste(im, (x, 100))
    d = ImageDraw.Draw(canvas)
    d.text((x + 20, 10), letter, font=font_big, fill="black")
    x += im.size[0]
save300(canvas, "Fig4_volcano_three_cohorts.png")

# --- Fig 9：HPA 免疫组化 2 行 × 5 列面板（a-j） ---
genes = ["HMOX1", "ATF4", "NFE2L2", "AMFR", "IGFBP6"]
cell = 750
hdr = 90
cols, rows = 5, 2
canvas = Image.new("RGB", (cols * cell, hdr + rows * cell), "white")
d = ImageDraw.Draw(canvas)
for ci, gene in enumerate(genes):
    # 列标题
    tw = d.textlength(gene, font=font_gene)
    d.text((ci * cell + (cell - tw) // 2, 12), gene, font=font_gene, fill="black")
    for ri in range(rows):
        img = Image.open(os.path.join(SRC, "hpa", f"{gene}_{ri+1}.jpg")).convert("RGB")
        canvas.paste(img, (ci * cell, hdr + ri * cell))
        letter = chr(ord("a") + ci * 2 + ri)
        d.text((ci * cell + 18, hdr + ri * cell + 14), letter, font=font_big, fill="black")
save300(canvas, "Fig9_HPA_IHC_panel.png")

# --- 打印有效分辨率报告 ---
print("\n=== 有效分辨率（放置宽度换算） ===")
for f in sorted(os.listdir(OUT)):
    if not f.endswith(".png"):
        continue
    im = Image.open(os.path.join(OUT, f))
    dpi180 = im.size[0] / (180 / 25.4)
    dpi85 = im.size[0] / (85 / 25.4)
    print(f"{f:36s} {im.size[0]:5d}px -> 180mm宽={dpi180:5.0f}dpi, 85mm宽={dpi85:5.0f}dpi")
