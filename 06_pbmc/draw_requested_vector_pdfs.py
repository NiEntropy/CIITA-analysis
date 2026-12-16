"""Export vector versions of the PBMC expression and repertoire panels."""

from __future__ import annotations

import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
from reportlab.lib.colors import Color, HexColor
from reportlab.lib.units import mm
from reportlab.pdfgen import canvas


# Keep all study data and generated files outside the source directories.
WORK = Path(os.environ.get("CIITA_WORK") or Path(__file__).resolve().parents[1] / "work")
BASE = WORK.expanduser().resolve() / "06_pbmc"
TABLES = BASE / "tables"
OUT = BASE / "output/pdf"

SAMPLES = ["NC1", "NC2", "NC3", "CIITA_OE1", "CIITA_OE2", "CIITA_OE3"]
SHORT_SAMPLES = ["NC1", "NC2", "NC3", "OE1", "OE2", "OE3"]
GROUP = {sample: ("CIITA-OE" if sample.startswith("CIITA_OE") else "NC") for sample in SAMPLES}

BLUE = "#4C78A8"
RED = "#E45756"
DARK = "#18212B"
MUTED = "#606A78"
GRID = "#DCE2E8"
PALE = "#F4F6F8"

SAMPLE_COLORS = {
    "NC1": "#2F5D8A",
    "NC2": "#4C78A8",
    "NC3": "#80A6C8",
    "CIITA_OE1": "#B73E3D",
    "CIITA_OE2": "#E45756",
    "CIITA_OE3": "#F08B82",
}


def hfill(pdf: canvas.Canvas, color: str) -> None:
    pdf.setFillColor(HexColor(color))


def hstroke(pdf: canvas.Canvas, color: str) -> None:
    pdf.setStrokeColor(HexColor(color))


def blend(c1: tuple[int, int, int], c2: tuple[int, int, int], t: float) -> tuple[int, int, int]:
    t = max(0.0, min(1.0, t))
    return tuple(round(a + (b - a) * t) for a, b in zip(c1, c2))


def rgb255(value: tuple[int, int, int]) -> Color:
    return Color(value[0] / 255, value[1] / 255, value[2] / 255)


def z_color(value: float) -> Color:
    value = max(-1.5, min(1.5, float(value)))
    blue, white, red = (49, 95, 140), (247, 247, 247), (200, 71, 69)
    rgb = blend(blue, white, (value + 1.5) / 1.5) if value < 0 else blend(white, red, value / 1.5)
    return rgb255(rgb)


def centered(pdf: canvas.Canvas, x: float, y: float, text: str, font: str, size: float) -> None:
    pdf.setFont(font, size)
    pdf.drawString(x - pdf.stringWidth(text, font, size) / 2, y, text)


def multiline_centered(
    pdf: canvas.Canvas,
    x: float,
    center_y: float,
    lines: list[str],
    font: str,
    size: float,
    leading: float,
) -> None:
    first_y = center_y + (len(lines) - 1) * leading / 2 - size * 0.3
    for index, line in enumerate(lines):
        centered(pdf, x, first_y - index * leading, line, font, size)


def make_canvas(path: Path, width_mm: float, height_mm: float, title: str) -> canvas.Canvas:
    path.parent.mkdir(parents=True, exist_ok=True)
    pdf = canvas.Canvas(str(path), pagesize=(width_mm * mm, height_mm * mm), pageCompression=1)
    pdf.setTitle(title)
    pdf.setSubject("CIITA-OE versus NC humanized-mouse peripheral blood analysis")
    pdf.setAuthor("CIITA manuscript analysis")
    return pdf


def draw_immune_heatmap() -> None:
    path = OUT / "Fig6_Immune_program_heatmap.pdf"
    data = pd.read_csv(TABLES / "Fig6_Immune_program_heatmap_values.tsv", sep="\t")
    pdf = make_canvas(path, 90, 90, "Peripheral blood immune-program remodeling")
    width, height = 90 * mm, 90 * mm

    hfill(pdf, DARK)
    pdf.setFont("Helvetica-Bold", 9.0)
    pdf.drawString(4.0, height - 12.0, "Peripheral blood immune-program remodeling")
    hfill(pdf, MUTED)
    pdf.setFont("Helvetica", 4.5)
    pdf.drawString(4.0, height - 19.0, "HCT116 humanized mice: CIITA-OE versus NC")
    pdf.setFont("Helvetica", 3.6)
    pdf.drawString(4.0, height - 24.5, "Heatmap: log2(FPKM + 1), row Z-score | Right: DESeq2 effect size")

    matrix_x, cell_w = 111.0, 12.0
    heat_top, row_h = 207.5, 5.15
    gene_right = matrix_x - 4.0
    bar_x, bar_w = 198.0, 51.0
    matrix_w = cell_w * 6

    # Group and sample headers.
    hfill(pdf, BLUE)
    pdf.rect(matrix_x, heat_top + 9.2, cell_w * 3 - 0.4, 2.7, stroke=0, fill=1)
    hfill(pdf, RED)
    pdf.rect(matrix_x + cell_w * 3, heat_top + 9.2, cell_w * 3 - 0.4, 2.7, stroke=0, fill=1)
    hfill(pdf, "#355E87")
    centered(pdf, matrix_x + 1.5 * cell_w, heat_top + 17.1, "NC", "Helvetica-Bold", 4.7)
    hfill(pdf, "#C84645")
    centered(pdf, matrix_x + 4.5 * cell_w, heat_top + 17.1, "CIITA-OE", "Helvetica-Bold", 4.7)
    hfill(pdf, DARK)
    for index, label in enumerate(SHORT_SAMPLES):
        centered(pdf, matrix_x + (index + 0.5) * cell_w, heat_top + 13.4, label, "Helvetica-Bold", 3.5)

    hfill(pdf, DARK)
    centered(pdf, bar_x + bar_w / 2, heat_top + 17.1, "DESeq2 log2FC", "Helvetica-Bold", 4.6)
    hfill(pdf, MUTED)
    centered(pdf, bar_x + bar_w / 2, heat_top + 12.7, "CIITA-OE vs NC", "Helvetica", 3.3)
    for tick in (0, 1, 2):
        x = bar_x + tick / 2.6 * bar_w
        hstroke(pdf, GRID)
        pdf.setLineWidth(0.35)
        pdf.line(x, heat_top - len(data) * row_h, x, heat_top + 7.2)
        hfill(pdf, MUTED)
        centered(pdf, x, heat_top + 8.0, str(tick), "Helvetica", 3.0)

    z_columns = [f"{sample}_row_Z" for sample in SAMPLES]
    for row_index, row in data.reset_index(drop=True).iterrows():
        y = heat_top - (row_index + 1) * row_h
        hfill(pdf, DARK)
        pdf.setFont("Helvetica-Bold", 3.75)
        pdf.drawRightString(gene_right, y + 1.35, str(row["gene"]))
        for column_index, column in enumerate(z_columns):
            pdf.setFillColor(z_color(float(row[column])))
            pdf.rect(matrix_x + column_index * cell_w, y, cell_w - 0.35, row_h - 0.3, stroke=0, fill=1)
        fc = max(0.0, float(row["log2FoldChange_OE_vs_NC"]))
        hfill(pdf, "#D95F59")
        pdf.roundRect(bar_x, y + 1.05, min(fc / 2.6, 1.0) * bar_w, row_h - 2.1, 0.7, stroke=0, fill=1)
        hfill(pdf, "#7F1D1D")
        pdf.setFont("Helvetica-Bold", 2.9)
        pdf.drawString(min(bar_x + fc / 2.6 * bar_w + 1.0, width - 6.0), y + 1.35, str(row["significance"]))

    module_colors = {"Display": "#3B82B4", "Recruit": "#2A9D8F", "Activate": "#D95F59"}
    module_ranges = {"Display": (0, 7), "Recruit": (7, 14), "Activate": (14, 32)}
    for module, (start, end) in module_ranges.items():
        top = heat_top - start * row_h
        bottom = heat_top - end * row_h
        hfill(pdf, module_colors[module])
        pdf.roundRect(4.0, bottom + 0.2, 19.5, top - bottom - 0.4, 2.2, stroke=0, fill=1)
        pdf.setFillColorRGB(1, 1, 1)
        multiline_centered(pdf, 13.75, (top + bottom) / 2, [module], "Helvetica-Bold", 5.5, 6.0)

    submodule_lines = {
        "CIITA-MHC antigen display": ["CIITA-MHC", "antigen display"],
        "Chemotaxis / DC recruitment and activation": ["Chemotaxis / DC", "recruitment and activation"],
        "Immediate T-cell activation": ["Immediate T-cell", "activation"],
        "NK / cytotoxic effector": ["NK / cytotoxic", "effector"],
        "Proliferation": ["Proliferation"],
    }
    cursor = 0
    for submodule, subframe in data.groupby("submodule", sort=False):
        count = len(subframe)
        top = heat_top - cursor * row_h
        bottom = heat_top - (cursor + count) * row_h
        hfill(pdf, MUTED)
        multiline_centered(pdf, 64.0, (top + bottom) / 2, submodule_lines[str(submodule)], "Helvetica", 3.4, 4.0)
        cursor += count

    for boundary in (7, 14):
        y = heat_top - boundary * row_h
        hstroke(pdf, "#64748B")
        pdf.setLineWidth(0.65)
        pdf.line(3.0, y, width - 3.0, y)

    # Row-Z legend.
    legend_x, legend_y, legend_w = 101.0, 21.0, 75.0
    for segment in range(150):
        z = -1.5 + 3.0 * segment / 149
        pdf.setFillColor(z_color(z))
        x0 = legend_x + segment / 150 * legend_w
        pdf.rect(x0, legend_y, legend_w / 150 + 0.05, 3.8, stroke=0, fill=1)
    hfill(pdf, DARK)
    centered(pdf, legend_x + legend_w / 2, legend_y + 6.0, "Relative expression (row Z-score)", "Helvetica-Bold", 3.7)
    hfill(pdf, MUTED)
    pdf.setFont("Helvetica", 3.0)
    pdf.drawString(legend_x - 1.0, legend_y - 4.2, "-1.5")
    centered(pdf, legend_x + legend_w / 2, legend_y - 4.2, "0", "Helvetica", 3.0)
    pdf.drawRightString(legend_x + legend_w + 1.0, legend_y - 4.2, "+1.5")
    pdf.setFont("Helvetica", 2.9)
    pdf.drawRightString(width - 4.0, 7.0, "* FDR < 0.05   ** FDR < 0.01   *** FDR < 0.001")

    pdf.showPage()
    pdf.save()


def draw_diversity_summary() -> None:
    path = OUT / "Fig1_TRB_diversity_summary.pdf"
    metrics = pd.read_csv(TABLES / "diversity_metrics.tsv", sep="\t")
    rare = pd.read_csv(TABLES / "rarefaction_metrics.tsv", sep="\t")
    summary = pd.read_csv(TABLES / "group_comparison_metrics.tsv", sep="\t")
    data = metrics.merge(rare, on=["sample", "group", "locus"])
    data = data[data["locus"].eq("TRB")].set_index("sample")
    pdf = make_canvas(path, 46, 60, "TRB repertoire diversity and dominance")
    width, height = 46 * mm, 60 * mm

    hfill(pdf, DARK)
    pdf.setFont("Helvetica-Bold", 6.7)
    pdf.drawString(3.0, height - 8.0, "TRB repertoire diversity and dominance")
    hfill(pdf, MUTED)
    pdf.setFont("Helvetica", 3.5)
    pdf.drawString(3.0, height - 13.5, "Productive CDR3aa clonotypes; n=3 biological samples/group")

    specs = [
        ("A", "clonality_1_minus_pielou", "Clonality (1 - Pielou)"),
        ("B", "shannon", "Shannon diversity"),
        ("C", "top10_fraction", "Top 10 clone fraction"),
        ("D", "rarefied_richness_mean", "Rarefied richness"),
    ]
    panels = [(3.0, 96.0), (67.5, 96.0), (3.0, 34.0), (67.5, 34.0)]
    panel_w, panel_h = 59.0, 52.0
    for (letter, metric, title), (x0, y0) in zip(specs, panels):
        values = {sample: float(data.loc[sample, metric]) for sample in SAMPLES}
        y_values = list(values.values())
        ymin, ymax = min(y_values), max(y_values)
        pad = (ymax - ymin) * 0.28 or max(abs(ymax), 1.0) * 0.1
        ymin, ymax = ymin - pad, ymax + pad
        left, right, bottom, top = x0 + 10.0, x0 + panel_w - 2.0, y0 + 7.0, y0 + panel_h - 11.0

        hfill(pdf, DARK)
        pdf.setFont("Helvetica-Bold", 4.6)
        pdf.drawString(x0, y0 + panel_h - 5.0, letter)
        pdf.setFont("Helvetica-Bold", 4.2)
        pdf.drawString(x0 + 6.0, y0 + panel_h - 5.0, title)
        for frac in (0.0, 0.5, 1.0):
            value = ymin + frac * (ymax - ymin)
            y = bottom + frac * (top - bottom)
            hstroke(pdf, GRID)
            pdf.setLineWidth(0.3)
            pdf.line(left, y, right, y)
            hfill(pdf, MUTED)
            pdf.setFont("Helvetica", 2.55)
            if metric == "rarefied_richness_mean":
                label = f"{value:.0f}"
            elif metric == "shannon":
                label = f"{value:.1f}"
            else:
                label = f"{value:.2f}"
            pdf.drawRightString(left - 1.4, y - 0.9, label)
        hstroke(pdf, "#4B5563")
        pdf.setLineWidth(0.45)
        pdf.line(left, bottom, left, top)
        pdf.line(left, bottom, right, bottom)

        centers = {"NC": left + (right - left) * 0.30, "CIITA-OE": left + (right - left) * 0.74}
        for group in ("NC", "CIITA-OE"):
            members = [sample for sample in SAMPLES if GROUP[sample] == group]
            color = BLUE if group == "NC" else RED
            for index, sample in enumerate(members):
                value = values[sample]
                x = centers[group] + (index - 1) * 2.5
                y = bottom + (value - ymin) / (ymax - ymin) * (top - bottom)
                hfill(pdf, color)
                pdf.circle(x, y, 1.45, stroke=0, fill=1)
            mean = float(np.mean([values[sample] for sample in members]))
            ymean = bottom + (mean - ymin) / (ymax - ymin) * (top - bottom)
            hstroke(pdf, DARK)
            pdf.setLineWidth(0.8)
            pdf.line(centers[group] - 5.0, ymean, centers[group] + 5.0, ymean)
            hfill(pdf, DARK)
            centered(pdf, centers[group], bottom - 4.7, group, "Helvetica-Bold", 3.1)
        p = float(
            summary[(summary["locus"].eq("TRB")) & (summary["metric"].eq(metric))][
                "exact_permutation_p_two_sided"
            ].iloc[0]
        )
        hfill(pdf, MUTED)
        pdf.setFont("Helvetica", 2.8)
        pdf.drawRightString(right, top - 3.2, f"exact P={p:.2f}")

    hfill(pdf, MUTED)
    pdf.setFont("Helvetica", 3.0)
    pdf.drawString(3.0, 5.3, "Rarefaction depth = minimum productive TRB read count across samples.")
    pdf.showPage()
    pdf.save()


def draw_rank_abundance() -> None:
    path = OUT / "Fig2_TRB_rank_abundance.pdf"
    clones = pd.read_csv(TABLES / "productive_tcr_clonotypes.tsv", sep="\t", low_memory=False)
    clones = clones[clones["locus"].eq("TRB")]
    pdf = make_canvas(path, 45, 30, "TRB clonotype rank-abundance")
    width, height = 45 * mm, 30 * mm
    hfill(pdf, DARK)
    pdf.setFont("Helvetica-Bold", 6.3)
    pdf.drawString(3.0, height - 7.8, "TRB clonotype rank-abundance")
    hfill(pdf, MUTED)
    pdf.setFont("Helvetica", 3.25)
    pdf.drawString(3.0, height - 12.8, "Productive CDR3aa clonotypes; within-sample frequency")

    left, right, bottom, top = 15.0, width - 3.5, 13.0, height - 18.5
    x_min, x_max, y_min, y_max = 0.0, 3.0, -4.0, -0.7

    def px(rank: float) -> float:
        return left + math.log10(rank) / (x_max - x_min) * (right - left)

    def py(freq: float) -> float:
        return bottom + (math.log10(freq) - y_min) / (y_max - y_min) * (top - bottom)

    for value in (1, 10, 100, 1000):
        x = px(value)
        hstroke(pdf, GRID)
        pdf.setLineWidth(0.25)
        pdf.line(x, bottom, x, top)
        hfill(pdf, MUTED)
        centered(pdf, x, bottom - 4.0, str(value), "Helvetica", 2.8)
    for pct in (10, 1, 0.1, 0.01):
        y = py(pct / 100)
        hstroke(pdf, GRID)
        pdf.setLineWidth(0.25)
        pdf.line(left, y, right, y)
        hfill(pdf, MUTED)
        pdf.setFont("Helvetica", 2.8)
        pdf.drawRightString(left - 1.2, y - 0.9, f"{pct:g}%")
    hstroke(pdf, "#4B5563")
    pdf.setLineWidth(0.4)
    pdf.line(left, bottom, left, top)
    pdf.line(left, bottom, right, bottom)

    for sample in SAMPLES:
        sub = clones[clones["sample"].eq(sample)].sort_values("frequency", ascending=False)
        points = [(rank, float(freq)) for rank, freq in enumerate(sub["frequency"], start=1) if rank <= 1000 and freq > 0]
        if len(points) < 2:
            continue
        path_obj = pdf.beginPath()
        path_obj.moveTo(px(points[0][0]), py(points[0][1]))
        for rank, freq in points[1:]:
            path_obj.lineTo(px(rank), py(freq))
        hstroke(pdf, SAMPLE_COLORS[sample])
        pdf.setLineWidth(0.65)
        pdf.setLineJoin(1)
        pdf.drawPath(path_obj, stroke=1, fill=0)

    hfill(pdf, DARK)
    centered(pdf, (left + right) / 2, 3.0, "Clonotype rank", "Helvetica-Bold", 3.4)
    pdf.saveState()
    pdf.translate(4.2, (bottom + top) / 2)
    pdf.rotate(90)
    centered(pdf, 0, 0, "Frequency", "Helvetica-Bold", 3.4)
    pdf.restoreState()

    # Compact 2-column sample legend over a white background.
    legend_x, legend_y = right - 42.0, top - 2.0
    pdf.setFillColorRGB(1, 1, 1)
    pdf.roundRect(legend_x - 2.0, legend_y - 14.0, 44.0, 15.5, 1.0, stroke=0, fill=1)
    pairs = [("NC1", "CIITA_OE1"), ("NC2", "CIITA_OE2"), ("NC3", "CIITA_OE3")]
    for row, pair in enumerate(pairs):
        y = legend_y - row * 4.3
        for column, sample in enumerate(pair):
            x = legend_x + column * 21.5
            hstroke(pdf, SAMPLE_COLORS[sample])
            pdf.setLineWidth(0.75)
            pdf.line(x, y, x + 5.0, y)
            hfill(pdf, DARK)
            pdf.setFont("Helvetica", 2.8)
            pdf.drawString(x + 6.2, y - 0.9, sample.replace("CIITA_OE", "OE"))

    pdf.showPage()
    pdf.save()


def draw_clonal_size() -> None:
    path = OUT / "Fig3_TRB_clonal_size.pdf"
    clones = pd.read_csv(TABLES / "productive_tcr_clonotypes.tsv", sep="\t", low_memory=False)
    clones = clones[clones["locus"].eq("TRB")]
    categories = [
        ("Hyperexpanded", ">=5%", 0.05, 1.01, "#9B2226"),
        ("Large", "1-5%", 0.01, 0.05, "#E76F51"),
        ("Medium", "0.1-1%", 0.001, 0.01, "#F4A261"),
        ("Rare", "<0.1%", 0.0, 0.001, "#2A9D8F"),
    ]
    pdf = make_canvas(path, 45, 30, "TRB clonal-size composition")
    width, height = 45 * mm, 30 * mm
    hfill(pdf, DARK)
    pdf.setFont("Helvetica-Bold", 6.3)
    pdf.drawString(3.0, height - 7.8, "TRB clonal-size composition")
    hfill(pdf, MUTED)
    pdf.setFont("Helvetica", 3.2)
    pdf.drawString(3.0, height - 12.8, "Fraction of productive TRB reads")

    left, right, bottom, top = 14.0, 88.0, 13.0, height - 18.5
    for pct in (0, 50, 100):
        y = bottom + pct / 100 * (top - bottom)
        hstroke(pdf, GRID)
        pdf.setLineWidth(0.25)
        pdf.line(left, y, right, y)
        hfill(pdf, MUTED)
        pdf.setFont("Helvetica", 2.9)
        pdf.drawRightString(left - 1.2, y - 0.9, f"{pct}%")
    hstroke(pdf, "#4B5563")
    pdf.setLineWidth(0.4)
    pdf.line(left, bottom, left, top)
    pdf.line(left, bottom, right, bottom)

    bar_w, gap = 8.0, 3.5
    first_x = left + 3.5
    for sample_index, sample in enumerate(SAMPLES):
        x = first_x + sample_index * (bar_w + gap)
        sub = clones[clones["sample"].eq(sample)]
        y = bottom
        for _, _, lo, hi, color in reversed(categories):
            fraction = float(sub.loc[(sub["frequency"] >= lo) & (sub["frequency"] < hi), "frequency"].sum())
            segment_h = fraction * (top - bottom)
            hfill(pdf, color)
            pdf.rect(x, y, bar_w, segment_h, stroke=0, fill=1)
            pdf.setStrokeColorRGB(1, 1, 1)
            pdf.setLineWidth(0.25)
            pdf.line(x, y + segment_h, x + bar_w, y + segment_h)
            y += segment_h
        hfill(pdf, DARK)
        centered(pdf, x + bar_w / 2, bottom - 4.0, SHORT_SAMPLES[sample_index], "Helvetica-Bold", 2.9)

    hstroke(pdf, "#9AA3AE")
    pdf.setDash(1.1, 1.1)
    divider_x = first_x + 3 * (bar_w + gap) - gap / 2
    pdf.line(divider_x, bottom, divider_x, top)
    pdf.setDash()

    legend_x, legend_y = 95.0, top - 1.5
    hfill(pdf, DARK)
    pdf.setFont("Helvetica-Bold", 3.5)
    pdf.drawString(legend_x, legend_y, "Clone size")
    for index, (label, threshold, _, _, color) in enumerate(categories):
        y = legend_y - 6.0 - index * 7.4
        hfill(pdf, color)
        pdf.rect(legend_x, y - 1.0, 4.2, 4.2, stroke=0, fill=1)
        hfill(pdf, DARK)
        pdf.setFont("Helvetica", 2.9)
        pdf.drawString(legend_x + 5.8, y, label)
        hfill(pdf, MUTED)
        pdf.setFont("Helvetica", 2.6)
        pdf.drawString(legend_x + 5.8, y - 3.1, threshold)

    pdf.showPage()
    pdf.save()


def main() -> None:
    draw_immune_heatmap()
    draw_diversity_summary()
    draw_rank_abundance()
    draw_clonal_size()
    for name in [
        "Fig6_Immune_program_heatmap.pdf",
        "Fig1_TRB_diversity_summary.pdf",
        "Fig2_TRB_rank_abundance.pdf",
        "Fig3_TRB_clonal_size.pdf",
    ]:
        print(OUT / name)


if __name__ == "__main__":
    main()
