"""Combine repertoire statistics and plots into publication panels."""

from __future__ import annotations

import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
from reportlab.lib.colors import Color, HexColor, white
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas


# Keep all study data and generated files outside the source directories.
WORK = Path(os.environ.get("CIITA_WORK") or Path(__file__).resolve().parents[1] / "work")
BASE = WORK.expanduser().resolve() / "06_pbmc"
ROOT_TABLES = BASE / "tables"
PRISM = BASE / "Prism_unpaired_ttest"
P_TABLES = PRISM / "tables"
OUT = PRISM / "output" / "pdf"
PREVIEW = PRISM / "output" / "preview"

PAGE_W = 180 * mm
PAGE_H = 98 * mm

NAVY = HexColor("#1F2937")
AXIS = HexColor("#44546A")
GRID = HexColor("#D9E0E8")
BLUE = HexColor("#4C78A8")
BLUE2 = HexColor("#2F5D8A")
BLUE3 = HexColor("#80A6C8")
RED = HexColor("#E45756")
RED2 = HexColor("#B73E3D")
RED3 = HexColor("#F08B82")
MUTED = HexColor("#647184")
COLORS = {
    "NC1": BLUE2, "NC2": BLUE, "NC3": BLUE3,
    "CIITA_OE1": RED2, "CIITA_OE2": RED, "CIITA_OE3": RED3,
}
SIZE_COLORS = {
    "Rare_lt_0.1pct": HexColor("#2A9D8F"),
    "Medium_0.1_to_1pct": HexColor("#F4A261"),
    "Large_1_to_5pct": HexColor("#E76F51"),
    "Hyperexpanded_ge_5pct": HexColor("#9B2226"),
}


def register_fonts() -> None:
    regular = Path(os.getenv("CIITA_FONTS", "fonts")) / "arial.ttf"
    bold = Path(os.getenv("CIITA_FONTS", "fonts")) / "arialbd.ttf"
    if regular.exists() and bold.exists():
        pdfmetrics.registerFont(TTFont("Arial", str(regular)))
        pdfmetrics.registerFont(TTFont("Arial-Bold", str(bold)))
    else:
        global FONT, FONT_BOLD
        FONT, FONT_BOLD = "Helvetica", "Helvetica-Bold"


FONT = "Arial"
FONT_BOLD = "Arial-Bold"
register_fonts()


def cy(y_top: float) -> float:
    return PAGE_H - y_top


def text(c: canvas.Canvas, x: float, y_top: float, s: str, size: float = 7, bold: bool = False,
         color=NAVY, align: str = "left") -> None:
    c.setFont(FONT_BOLD if bold else FONT, size)
    c.setFillColor(color)
    width = pdfmetrics.stringWidth(s, FONT_BOLD if bold else FONT, size)
    if align == "right":
        x -= width
    elif align == "center":
        x -= width / 2
    c.drawString(x, cy(y_top) - size * 0.78, s)


def line(c, x1, y1, x2, y2, color=AXIS, width=0.7, dash=None):
    c.setStrokeColor(color)
    c.setLineWidth(width)
    c.setDash(dash or [])
    c.line(x1, cy(y1), x2, cy(y2))
    c.setDash([])


def rect(c, x, y_top, w, h, fill=None, stroke=None, width=0.5):
    c.setLineWidth(width)
    if fill is not None:
        c.setFillColor(fill)
    if stroke is not None:
        c.setStrokeColor(stroke)
    c.rect(x, cy(y_top + h), w, h, fill=1 if fill is not None else 0, stroke=1 if stroke is not None else 0)


def circle(c, x, y_top, r, fill, stroke=white):
    c.setFillColor(fill)
    c.setStrokeColor(stroke)
    c.setLineWidth(0.4)
    c.circle(x, cy(y_top), r, fill=1, stroke=1)


def p_label(p: float) -> str:
    if p < 0.0001:
        return "P<0.0001"
    if p < 0.001:
        return f"P={p:.4f}"
    return f"P={p:.3f}"


def format_tick(v: float, span: float) -> str:
    if abs(v) >= 100:
        return f"{v:.0f}"
    if abs(v) >= 10:
        return f"{v:.1f}"
    if span < 0.2:
        return f"{v:.2f}"
    return f"{v:.1f}"


def dotplot(c, box, title, nc, oe, p, title_size=8.2, oe_label="CIITA-OE"):
    x, y, w, h = box
    text(c, x, y, title, title_size, True)
    left, right = x + 21, x + w - 4
    top, bottom = y + 18, y + h - 16
    vals = np.array(list(nc) + list(oe), dtype=float)
    vmin, vmax = float(vals.min()), float(vals.max())
    pad = (vmax - vmin) * 0.22 or max(abs(vmax), 1.0) * 0.1
    ymin, ymax = vmin - pad, vmax + pad
    for tick in np.linspace(ymin, ymax, 3):
        yy = bottom - (tick - ymin) / (ymax - ymin) * (bottom - top)
        line(c, left, yy, right, yy, GRID, 0.45)
        text(c, left - 3, yy - 2.4, format_tick(tick, ymax - ymin), 5.7, color=MUTED, align="right")
    line(c, left, top, left, bottom, AXIS, 0.8)
    line(c, left, bottom, right, bottom, AXIS, 0.8)
    gx = [left + (right - left) * 0.30, left + (right - left) * 0.75]
    for center, values, color in [(gx[0], nc, BLUE), (gx[1], oe, RED)]:
        for jitter, value in zip([-4.2, 0, 4.2], values):
            yy = bottom - (value - ymin) / (ymax - ymin) * (bottom - top)
            circle(c, center + jitter, yy, 2.5, color)
        mean = float(np.mean(values))
        yy = bottom - (mean - ymin) / (ymax - ymin) * (bottom - top)
        line(c, center - 9, yy, center + 9, yy, NAVY, 1.7)
    text(c, gx[0], bottom + 5, "NC", 6.5, True, align="center")
    text(c, gx[1], bottom + 5, oe_label, 6.5, True, align="center")
    text(c, right, top + 1.5, p_label(float(p)), 5.6, color=MUTED, align="right")


def draw_rank_abundance(c, box, clones):
    x, y, w, h = box
    text(c, x, y, "b", 19, True, color=HexColor("#17120F"))
    text(c, x + 22, y + 2, "TRB clonotype rank-abundance", 10.5, True)
    text(c, x + 22, y + 15, "Productive CDR3aa clonotypes; within-sample frequency", 7.3, color=MUTED)
    left, right = x + 43, x + w - 8
    top, bottom = y + 31, y + h - 21
    xmin, xmax = 0.0, 3.0
    ymin, ymax = -4.0, -0.65
    for rank in [1, 10, 100, 1000]:
        xx = left + math.log10(rank) / xmax * (right - left)
        line(c, xx, top, xx, bottom, GRID, 0.45)
        text(c, xx, bottom + 4, str(rank), 5.5, color=MUTED, align="center")
    for pct in [10, 1, 0.1, 0.01]:
        logv = math.log10(pct / 100.0)
        yy = bottom - (logv - ymin) / (ymax - ymin) * (bottom - top)
        line(c, left, yy, right, yy, GRID, 0.45)
        text(c, left - 4, yy - 2, f"{pct:g}%", 5.5, color=MUTED, align="right")
    line(c, left, top, left, bottom, AXIS, 0.8)
    line(c, left, bottom, right, bottom, AXIS, 0.8)
    for sample in COLORS:
        sub = clones[(clones["sample"] == sample) & (clones["locus"] == "TRB")].sort_values("frequency", ascending=False)
        pts = []
        for r, f in enumerate(sub["frequency"], 1):
            if r > 1000 or f <= 0:
                continue
            xx = left + math.log10(r) / xmax * (right - left)
            yy = bottom - (math.log10(f) - ymin) / (ymax - ymin) * (bottom - top)
            pts.append((xx, yy))
        c.setStrokeColor(COLORS[sample])
        c.setLineWidth(1.1)
        path = c.beginPath()
        if pts:
            path.moveTo(pts[0][0], cy(pts[0][1]))
            for xx, yy in pts[1:]:
                path.lineTo(xx, cy(yy))
            c.drawPath(path)
    text(c, (left + right) / 2, bottom + 13, "Clonotype rank", 6.3, True, align="center")
    text(c, left - 29, (top + bottom) / 2, "Frequency", 6.3, True, align="center")
    lx, ly = right - 69, top + 1
    for i, sample in enumerate(COLORS):
        col = i % 3
        row = i // 3
        xx = lx + col * 25
        yy = ly + row * 9
        line(c, xx, yy + 3, xx + 8, yy + 3, COLORS[sample], 1.6)
        text(c, xx + 10, yy, sample.replace("CIITA_", ""), 5.2)


def draw_clonal_size(c, box, size_values):
    x, y, w, h = box
    text(c, x, y, "c", 19, True, color=HexColor("#17120F"))
    text(c, x + 22, y + 2, "TRB clonal-size composition", 10.5, True)
    text(c, x + 22, y + 15, "Fraction of productive TRB reads", 7.3, color=MUTED)
    left, right = x + 42, x + w - 71
    top, bottom = y + 29, y + h - 15
    for pct in [0, 50, 100]:
        yy = bottom - pct / 100 * (bottom - top)
        line(c, left, yy, right, yy, GRID, 0.45)
        text(c, left - 4, yy - 2, f"{pct}%", 5.5, color=MUTED, align="right")
    line(c, left, top, left, bottom, AXIS, 0.8)
    line(c, left, bottom, right, bottom, AXIS, 0.8)
    samples = ["NC1", "NC2", "NC3", "CIITA_OE1", "CIITA_OE2", "CIITA_OE3"]
    categories = ["Rare_lt_0.1pct", "Medium_0.1_to_1pct", "Large_1_to_5pct", "Hyperexpanded_ge_5pct"]
    gap = (right - left) / 6
    bar_w = gap * 0.72
    for i, sample in enumerate(samples):
        center = left + gap * (i + 0.5)
        y_cursor = bottom
        for category in categories:
            row = size_values[(size_values["sample"] == sample) & (size_values["locus"] == "TRB") & (size_values["category"] == category)]
            frac = float(row["read_fraction"].iloc[0]) if len(row) else 0.0
            hh = frac * (bottom - top)
            rect(c, center - bar_w / 2, y_cursor - hh, bar_w, hh, SIZE_COLORS[category], white, 0.25)
            y_cursor -= hh
        text(c, center, bottom + 4, sample.replace("CIITA_", ""), 5.3, True, align="center")
    line(c, left + gap * 3, top, left + gap * 3, bottom, MUTED, 0.55, [2, 2])
    lx, ly = right + 13, top + 2
    text(c, lx, ly, "Clone size", 6.4, True)
    legends = [
        ("Hyperexpanded_ge_5pct", "Hyperexpanded", ">=5%"),
        ("Large_1_to_5pct", "Large", "1-5%"),
        ("Medium_0.1_to_1pct", "Medium", "0.1-1%"),
        ("Rare_lt_0.1pct", "Rare", "<0.1%"),
    ]
    for j, (cat, label, threshold) in enumerate(legends):
        yy = ly + 11 + j * 18
        rect(c, lx, yy, 8, 8, SIZE_COLORS[cat])
        text(c, lx + 11, yy, label, 5.6)
        text(c, lx + 11, yy + 7, threshold, 4.9, color=MUTED)


def draw_diversity_block(c, box, locus, metrics, tests, values, label, subtitle=None):
    x, y, w, h = box
    text(c, x, y, label, 17, True, color=HexColor("#17120F"))
    text(c, x + 20, y + 2, f"{locus} repertoire diversity", 10, True)
    if subtitle:
        text(c, x + 20, y + 14, subtitle, 6.6, color=MUTED)
    gap_x, gap_y = 8, 7
    top_offset = 24 if subtitle else 17
    pw = (w - gap_x) / 2
    ph = (h - top_offset - gap_y) / 2
    titles = {
        "shannon": "Shannon diversity",
        "clonality_1_minus_pielou": "Clonality (1-Pielou)",
        "top10_fraction": "Top 10 clone fraction",
        "rarefied_richness_mean": "Rarefied richness",
        "top1_fraction": "Top 1 clone fraction",
    }
    for idx, metric in enumerate(metrics):
        row, col = divmod(idx, 2)
        bx = x + col * (pw + gap_x)
        by = y + top_offset + row * (ph + gap_y)
        sub = values[(values["locus"] == locus) & (values["metric"] == metric)]
        nc = sub[sub["group"] == "NC"].sort_values("sample")["value"].to_numpy()
        oe = sub[sub["group"] == "CIITA-OE"].sort_values("sample")["value"].to_numpy()
        p = tests[(tests["locus"] == locus) & (tests["metric"] == metric)]["p_two_sided"].iloc[0]
        dotplot(c, (bx, by, pw, ph), titles[metric], nc, oe, p, 7.0, oe_label="OE")


def blend(z):
    z = max(-2.0, min(2.0, z)) / 2.0
    white_rgb = np.array([247, 247, 247], dtype=float)
    target = np.array([59, 110, 164] if z < 0 else [202, 62, 62], dtype=float)
    rgb = white_rgb * (1 - abs(z)) + target * abs(z)
    return Color(*(rgb / 255.0))


def draw_v_heatmap(c, box, usage, vtests):
    x, y, w, h = box
    text(c, x, y, "b", 17, True, color=HexColor("#17120F"))
    text(c, x + 20, y + 2, "Differential V-gene usage", 9.5, True)
    text(c, x + 20, y + 14, "Top FDR-ranked TRA/TRB genes; row Z-score", 6.2, color=MUTED)
    selected = []
    for locus in ["TRA", "TRB"]:
        sub = vtests[(vtests["locus"] == locus) & (vtests["mean_frequency_all_samples"] >= 0.001)].nsmallest(6, "BH_FDR_within_locus")
        selected.extend([(locus, g) for g in sub["v_gene"]])
    samples = ["NC1", "NC2", "NC3", "CIITA_OE1", "CIITA_OE2", "CIITA_OE3"]
    x0, y0 = x + 35, y + 29
    label_w = 40
    cw = (w - 42 - label_w) / 6
    ch = (h - 52) / len(selected)
    for j, sample in enumerate(samples):
        text(c, x0 + label_w + j * cw + cw / 2, y0 - 9, sample.replace("CIITA_", ""), 4.8, True, align="center")
    for i, (locus, gene) in enumerate(selected):
        row = usage[(usage["locus"] == locus) & (usage["v_gene"] == gene)].set_index("sample")["frequency"]
        vals = np.array([row.get(s, 0.0) for s in samples])
        z = (vals - vals.mean()) / vals.std(ddof=1) if vals.std(ddof=1) else np.zeros(6)
        yy = y0 + i * ch
        text(c, x0 + label_w - 3, yy + ch * 0.25, gene, 4.7, align="right")
        for j, value in enumerate(z):
            rect(c, x0 + label_w + j * cw, yy, cw - 0.5, ch - 0.4, blend(float(value)))
        if i == 5:
            line(c, x0, yy + ch + 1, x0 + label_w + 6 * cw, yy + ch + 1, MUTED, 0.45)
    text(c, x0 - 2, y0 + 2.5 * ch, "TRA", 5.3, True)
    text(c, x0 - 2, y0 + 8.5 * ch, "TRB", 5.3, True)
    bar_x, bar_y, bar_w, bar_h = x0 + label_w, y + h - 12, 58, 4
    steps = 24
    for i in range(steps):
        z = -2 + 4 * i / (steps - 1)
        rect(c, bar_x + i * bar_w / steps, bar_y, bar_w / steps + 0.1, bar_h, blend(z))
    text(c, bar_x, bar_y + 6, "-2", 4.3, color=MUTED, align="center")
    text(c, bar_x + bar_w / 2, bar_y + 6, "0", 4.3, color=MUTED, align="center")
    text(c, bar_x + bar_w, bar_y + 6, "+2", 4.3, color=MUTED, align="center")
    text(c, bar_x + bar_w + 7, bar_y - 0.2, "Z", 4.5, True, color=MUTED)


def draw_overlap(c, box, overlap):
    x, y, w, h = box
    text(c, x, y, "c", 17, True, color=HexColor("#17120F"))
    text(c, x + 20, y + 2, "TRB repertoire overlap", 9.5, True)
    text(c, x + 20, y + 14, "Exact productive CDR3aa + V + J clonotypes", 6.2, color=MUTED)
    samples = ["NC1", "NC2", "NC3", "CIITA_OE1", "CIITA_OE2", "CIITA_OE3"]
    for panel, (metric, title) in enumerate([("jaccard", "Jaccard"), ("morisita_horn", "Morisita-Horn")]):
        yy0 = y + 30 + panel * ((h - 34) / 2)
        available_h = (h - 39) / 2
        cell = min((w - 32) / 6, (available_h - 12) / 6)
        x0 = x + 29
        text(c, x0, yy0 - 7, title, 5.8, True)
        mat = overlap.pivot(index="sample_a", columns="sample_b", values=metric).loc[samples, samples]
        for j, sample in enumerate(samples):
            text(c, x0 + j * cell + cell / 2, yy0 + 2, sample.replace("CIITA_", ""), 3.8, True, align="center")
        for i, a in enumerate(samples):
            text(c, x0 - 2, yy0 + 8 + i * cell + cell * 0.25, a.replace("CIITA_", ""), 3.8, align="right")
            for j, b in enumerate(samples):
                value = float(mat.loc[a, b])
                lo = np.array([247, 250, 252], dtype=float)
                hi = np.array([32, 76, 124], dtype=float)
                rgb = (lo * (1 - value) + hi * value) / 255.0
                rect(c, x0 + j * cell, yy0 + 8 + i * cell, cell - 0.4, cell - 0.4, Color(*rgb))


def save_main(clones, size_values, tests, values):
    path = OUT / "Figure_TCR_repertoire_main.pdf"
    c = canvas.Canvas(str(path), pagesize=(PAGE_W, PAGE_H), pageCompression=1)
    c.setTitle("TCR repertoire main composite figure")
    text(c, 6, 5, "a", 19, True, color=HexColor("#17120F"))
    text(c, 27, 6, "TRB repertoire diversity and dominance", 11.2, True)
    text(c, 7, 20, "Productive CDR3aa clonotypes; n=3 biological samples/group", 7.2, color=MUTED)
    left_x, left_y, left_w, left_h = 7, 34, 247, PAGE_H - 40
    gap_x, gap_y = 10, 8
    pw, ph = (left_w - gap_x) / 2, (left_h - gap_y) / 2
    main_metrics = [
        ("clonality_1_minus_pielou", "Clonality (1-Pielou)"),
        ("shannon", "Shannon diversity"),
        ("top10_fraction", "Top 10 clone fraction"),
        ("rarefied_richness_mean", "Rarefied richness"),
    ]
    for idx, (metric, title_) in enumerate(main_metrics):
        row, col = divmod(idx, 2)
        bx, by = left_x + col * (pw + gap_x), left_y + row * (ph + gap_y)
        sub = values[(values["locus"] == "TRB") & (values["metric"] == metric)]
        nc = sub[sub["group"] == "NC"].sort_values("sample")["value"].to_numpy()
        oe = sub[sub["group"] == "CIITA-OE"].sort_values("sample")["value"].to_numpy()
        p = tests[(tests["locus"] == "TRB") & (tests["metric"] == metric)]["p_two_sided"].iloc[0]
        dotplot(c, (bx, by, pw, ph), title_, nc, oe, p)
    right_x = 270
    right_w = PAGE_W - right_x - 6
    draw_rank_abundance(c, (right_x, 5, right_w, 134), clones)
    draw_clonal_size(c, (right_x, 145, right_w, PAGE_H - 150), size_values)
    text(c, 10, PAGE_H - 7, "Rarefaction depth = minimum productive TRB read count across samples.", 5.7, color=MUTED)
    c.showPage(); c.save()
    return path


def save_s1(tests, values):
    path = OUT / "Supplementary_Figure_S1_TRA_TRG_diversity.pdf"
    c = canvas.Canvas(str(path), pagesize=(PAGE_W, PAGE_H), pageCompression=1)
    c.setTitle("Supplementary Figure S1 TRA and TRG diversity")
    text(c, 8, 5, "Supplementary Fig. S1 | TRA and TRG repertoire diversity", 11.2, True)
    metrics = ["shannon", "clonality_1_minus_pielou", "top10_fraction", "rarefied_richness_mean"]
    draw_diversity_block(c, (8, 22, 242, PAGE_H - 29), "TRA", metrics, tests, values, "a", "Productive TRA CDR3aa clonotypes")
    draw_diversity_block(c, (267, 22, PAGE_W - 275, PAGE_H - 29), "TRG", metrics, tests, values, "b", "Productive TRG CDR3aa clonotypes")
    text(c, PAGE_W - 8, PAGE_H - 6, "OE = CIITA-OE.", 5.2, color=MUTED, align="right")
    c.showPage(); c.save()
    return path


def save_s2(tests, values, usage, vtests, overlap):
    path = OUT / "Supplementary_Figure_S2_TRD_Vgene_overlap.pdf"
    c = canvas.Canvas(str(path), pagesize=(PAGE_W, PAGE_H), pageCompression=1)
    c.setTitle("Supplementary Figure S2 TRD V-gene and overlap")
    text(c, 8, 5, "Supplementary Fig. S2 | TRD, V-gene usage and repertoire overlap", 11.2, True)
    metrics = ["shannon", "clonality_1_minus_pielou", "top1_fraction", "rarefied_richness_mean"]
    draw_diversity_block(c, (8, 22, 166, PAGE_H - 30), "TRD", metrics, tests, values, "a", "Exploratory: low productive-clonotype count")
    draw_v_heatmap(c, (184, 22, 160, PAGE_H - 30), usage, vtests)
    draw_overlap(c, (354, 22, PAGE_W - 362, PAGE_H - 30), overlap)
    text(c, PAGE_W - 8, PAGE_H - 6, "OE = CIITA-OE.", 5.2, color=MUTED, align="right")
    c.showPage(); c.save()
    return path


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    PREVIEW.mkdir(parents=True, exist_ok=True)
    clones = pd.read_csv(ROOT_TABLES / "productive_tcr_clonotypes.tsv", sep="\t", low_memory=False)
    tests = pd.read_csv(P_TABLES / "all_locus_Prism_unpaired_ttest.tsv", sep="\t")
    values = pd.read_csv(P_TABLES / "sample_values_long.tsv", sep="\t")
    size_values = pd.read_csv(P_TABLES / "clonal_size_sample_values.tsv", sep="\t")
    usage = pd.read_csv(ROOT_TABLES / "v_gene_usage_long.tsv", sep="\t")
    vtests = pd.read_csv(P_TABLES / "V_gene_usage_Prism_unpaired_ttest.tsv", sep="\t")
    overlap = pd.read_csv(ROOT_TABLES / "trb_pairwise_overlap.tsv", sep="\t")
    paths = [
        save_main(clones, size_values, tests, values),
        save_s1(tests, values),
        save_s2(tests, values, usage, vtests, overlap),
    ]
    for path in paths:
        print(path)


if __name__ == "__main__":
    main()
