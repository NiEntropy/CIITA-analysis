"""Plot immune program expression and annotate provider-supplied differential results."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont
from reportlab.pdfgen import canvas


# Keep all study data and generated files outside the source directories.
WORK = Path(os.environ.get("CIITA_WORK") or Path(__file__).resolve().parents[1] / "work")
BASE = WORK.expanduser().resolve() / "06_pbmc"
RESULT_ROOT = BASE / "provider"
FPKM_FILE = RESULT_ROOT / "3.Quant/1.Count/gene_fpkm.xls"
DEG_FILE = RESULT_ROOT / "4.Differential/1.deglist/CIITA_OEvsNC/CIITA_OEvsNC_deg.xls"
PNG_OUT = BASE / "figures/Fig6_Immune_program_heatmap.png"
PDF_OUT = BASE / "output/pdf/Fig6_Immune_program_heatmap.pdf"
TABLE_OUT = BASE / "tables/Fig6_Immune_program_heatmap_values.tsv"

SAMPLES = ["NC1", "NC2", "NC3", "CIITA_OE1", "CIITA_OE2", "CIITA_OE3"]
DISPLAY_SAMPLES = ["NC1", "NC2", "NC3", "CIITA-OE1", "CIITA-OE2", "CIITA-OE3"]

GENE_LAYOUT = [
    ("Display", "CIITA-MHC\nantigen display", [
        "CIITA", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "CD74", "HLA-A", "B2M",
    ]),
    ("Recruit", "Chemotaxis / DC\nrecruitment and activation", [
        "CCL3", "CCL4", "CCL5", "CX3CR1", "ITGAX", "FCGR3A", "CD83",
    ]),
    ("Activate", "Immediate T-cell\nactivation", [
        "FOSB", "FOS", "JUN", "CD69", "TNFRSF9", "IFNG", "EOMES",
    ]),
    ("Activate", "NK / cytotoxic\neffector", [
        "KLRD1", "NKG7", "GNLY", "PRF1", "GZMB", "GZMH", "CTSW",
    ]),
    ("Activate", "Proliferation", [
        "MKI67", "TOP2A", "PCNA", "STMN1",
    ]),
]

MODULE_COLORS = {"Display": "#3B82B4", "Recruit": "#2A9D8F", "Activate": "#D95F59"}


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
    choices = [
        Path(os.getenv("CIITA_FONTS", "fonts")) / ("arialbd.ttf" if bold else "arial.ttf"),
        Path(os.getenv("CIITA_FONTS", "fonts")) / ("calibrib.ttf" if bold else "calibri.ttf"),
    ]
    for path in choices:
        if path.exists():
            return ImageFont.truetype(str(path), size=size)
    return ImageFont.load_default()


def significance_stars(q: float) -> str:
    if q < 0.001:
        return "***"
    if q < 0.01:
        return "**"
    if q < 0.05:
        return "*"
    return ""


def load_heatmap_data() -> pd.DataFrame:
    fpkm = pd.read_csv(FPKM_FILE, sep="\t", low_memory=False)
    deg = pd.read_csv(DEG_FILE, sep="\t", low_memory=False)
    requested = [gene for _, _, genes in GENE_LAYOUT for gene in genes]
    fpkm = fpkm[fpkm["gene_name"].isin(requested)].copy()
    fpkm["mean_fpkm"] = fpkm[SAMPLES].mean(axis=1)
    fpkm = fpkm.sort_values("mean_fpkm", ascending=False).drop_duplicates("gene_name")
    deg = deg[deg["gene_name"].isin(requested)].sort_values("padj").drop_duplicates("gene_name")

    rows = []
    for module, submodule, genes in GENE_LAYOUT:
        for gene in genes:
            expr_hit = fpkm[fpkm["gene_name"].eq(gene)]
            deg_hit = deg[deg["gene_name"].eq(gene)]
            if expr_hit.empty or deg_hit.empty:
                raise ValueError(f"Missing required gene: {gene}")
            expr = expr_hit.iloc[0]
            stat = deg_hit.iloc[0]
            log_expr = np.log2(expr[SAMPLES].astype(float).to_numpy() + 1.0)
            sd = log_expr.std(ddof=1)
            z = (log_expr - log_expr.mean()) / sd if sd > 0 else np.zeros_like(log_expr)
            row = {
                "module": module,
                "submodule": submodule.replace("\n", " "),
                "gene": gene,
                "log2FoldChange_OE_vs_NC": float(stat["log2FoldChange"]),
                "padj": float(stat["padj"]),
                "significance": significance_stars(float(stat["padj"])),
            }
            for sample, value, log_value, z_value in zip(SAMPLES, expr[SAMPLES].astype(float), log_expr, z):
                row[f"{sample}_FPKM"] = float(value)
                row[f"{sample}_log2_FPKM_plus_1"] = float(log_value)
                row[f"{sample}_row_Z"] = float(z_value)
            rows.append(row)
    return pd.DataFrame(rows)


def interpolate(c1: tuple[int, int, int], c2: tuple[int, int, int], t: float) -> tuple[int, int, int]:
    return tuple(int(a + (b - a) * t) for a, b in zip(c1, c2))


def z_color(value: float) -> tuple[int, int, int]:
    value = max(-1.5, min(1.5, float(value)))
    blue, white, red = (49, 95, 140), (247, 247, 247), (200, 71, 69)
    if value < 0:
        return interpolate(blue, white, (value + 1.5) / 1.5)
    return interpolate(white, red, value / 1.5)


def draw_multiline_center(draw: ImageDraw.ImageDraw, x: int, y: int, text: str, text_font, fill: str) -> None:
    lines = text.split("\n")
    spacing = 10
    boxes = [draw.textbbox((0, 0), line, font=text_font) for line in lines]
    heights = [box[3] - box[1] for box in boxes]
    total = sum(heights) + spacing * (len(lines) - 1)
    cursor = y - total / 2
    for line, box, height in zip(lines, boxes, heights):
        width = box[2] - box[0]
        draw.text((x - width / 2, cursor), line, fill=fill, font=text_font)
        cursor += height + spacing


def draw_heatmap(data: pd.DataFrame) -> None:
    n_genes = len(data)
    width, row_h = 3200, 76
    top, bottom = 450, 300
    height = top + n_genes * row_h + bottom
    image = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(image)
    heat_x, heat_y = 1020, top
    cell_w, heat_w = 220, 6 * 220
    fc_x, fc_w = heat_x + heat_w + 185, 430
    gene_x = heat_x - 35

    draw.text((75, 55), "Peripheral blood immune-program remodeling", fill="#1F2937", font=font(66, True))
    draw.text((75, 145), "HCT116 humanized mice: CIITA-OE versus NC", fill="#4B5563", font=font(33))
    draw.text((75, 198), "Heatmap: log2(FPKM + 1), row Z-score | Right panel: DESeq2 effect size", fill="#6B7280", font=font(27))

    for j, label in enumerate(DISPLAY_SAMPLES):
        x0 = heat_x + j * cell_w
        group_color = "#4C78A8" if j < 3 else "#E45756"
        draw.rectangle((x0, heat_y - 86, x0 + cell_w - 5, heat_y - 54), fill=group_color)
        bbox = draw.textbbox((0, 0), label, font=font(25, True))
        draw.text((x0 + (cell_w - (bbox[2] - bbox[0])) / 2, heat_y - 132), label, fill="#111827", font=font(25, True))
    draw.text((heat_x + 300, heat_y - 190), "NC", fill="#355E87", font=font(29, True))
    draw.text((heat_x + 920, heat_y - 190), "CIITA-OE", fill="#C84645", font=font(29, True))

    z_columns = [f"{sample}_row_Z" for sample in SAMPLES]
    for i, row in data.iterrows():
        y0 = heat_y + i * row_h
        label = row["gene"]
        bbox = draw.textbbox((0, 0), label, font=font(28, True))
        draw.text((gene_x - (bbox[2] - bbox[0]), y0 + 20), label, fill="#1F2937", font=font(28, True))
        for j, column in enumerate(z_columns):
            x0 = heat_x + j * cell_w
            draw.rectangle((x0, y0, x0 + cell_w - 5, y0 + row_h - 5), fill=z_color(row[column]))

    cursor = 0
    module_ranges: dict[str, list[int]] = {}
    for module, submodule, genes in GENE_LAYOUT:
        start, end = cursor, cursor + len(genes)
        module_ranges.setdefault(module, [start, end])
        module_ranges[module][1] = end
        center_y = heat_y + ((start + end) / 2) * row_h
        draw_multiline_center(draw, 580, center_y, submodule, font(24), "#4B5563")
        cursor = end
    for module, (start, end) in module_ranges.items():
        y0, y1 = heat_y + start * row_h, heat_y + end * row_h - 5
        color = MODULE_COLORS[module]
        draw.rounded_rectangle((70, y0, 330, y1), radius=22, fill=color)
        bbox = draw.textbbox((0, 0), module, font=font(38, True))
        draw.text((200 - (bbox[2] - bbox[0]) / 2, (y0 + y1) / 2 - 22), module, fill="white", font=font(38, True))

    for boundary in [7, 14]:
        y = heat_y + boundary * row_h - 3
        draw.line((55, y, fc_x + fc_w, y), fill="#64748B", width=5)

    max_fc = 2.6
    draw.text((fc_x, heat_y - 150), "DESeq2 log2FC", fill="#1F2937", font=font(30, True))
    draw.text((fc_x + 55, heat_y - 107), "CIITA-OE vs NC", fill="#4B5563", font=font(24))
    for tick in [0, 1, 2]:
        x = fc_x + tick / max_fc * fc_w
        draw.line((x, heat_y - 18, x, heat_y + n_genes * row_h), fill="#E5E7EB", width=3)
        draw.text((x - 8, heat_y - 55), str(tick), fill="#6B7280", font=font(21))
    for i, row in data.iterrows():
        y0 = heat_y + i * row_h
        fc = float(row["log2FoldChange_OE_vs_NC"])
        bar_w = max(4, fc / max_fc * fc_w)
        draw.rounded_rectangle((fc_x, y0 + 20, fc_x + bar_w, y0 + row_h - 20), radius=8, fill="#D95F59")
        draw.text((min(fc_x + bar_w + 10, fc_x + fc_w - 52), y0 + 18), row["significance"], fill="#7F1D1D", font=font(23, True))

    legend_x, legend_y, legend_w = 1160, height - 150, 760
    for k in range(legend_w):
        z = -1.5 + 3.0 * k / (legend_w - 1)
        draw.line((legend_x + k, legend_y, legend_x + k, legend_y + 34), fill=z_color(z), width=1)
    draw.text((legend_x - 20, legend_y + 48), "-1.5", fill="#4B5563", font=font(22))
    draw.text((legend_x + legend_w / 2 - 8, legend_y + 48), "0", fill="#4B5563", font=font(22))
    draw.text((legend_x + legend_w - 30, legend_y + 48), "+1.5", fill="#4B5563", font=font(22))
    draw.text((legend_x + 205, legend_y - 48), "Relative expression (row Z-score)", fill="#374151", font=font(25, True))
    draw.text((width - 790, height - 62), "* FDR < 0.05   ** FDR < 0.01   *** FDR < 0.001", fill="#6B7280", font=font(22))

    PNG_OUT.parent.mkdir(parents=True, exist_ok=True)
    PDF_OUT.parent.mkdir(parents=True, exist_ok=True)
    image.save(PNG_OUT, dpi=(300, 300))
    page_w, page_h = width / 300 * 72, height / 300 * 72
    pdf = canvas.Canvas(str(PDF_OUT), pagesize=(page_w, page_h), pageCompression=1)
    pdf.drawImage(str(PNG_OUT), 0, 0, width=page_w, height=page_h, preserveAspectRatio=True, mask="auto")
    pdf.showPage()
    pdf.save()


def main() -> None:
    data = load_heatmap_data()
    TABLE_OUT.parent.mkdir(parents=True, exist_ok=True)
    data.to_csv(TABLE_OUT, sep="\t", index=False)
    draw_heatmap(data)
    print(f"genes={len(data)}")
    print(PNG_OUT)
    print(PDF_OUT)
    print(TABLE_OUT)


if __name__ == "__main__":
    main()
