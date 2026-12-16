"""Render individual Reactome enrichment curves as vector PDFs."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
from reportlab.lib.colors import Color, HexColor
from reportlab.lib.units import mm
from reportlab.pdfgen import canvas

from draw_main_gsea import PATHWAYS, build_pathway, load_inputs, metric_color


# Keep all study data and generated files outside the source directories.
WORK = Path(os.environ.get("CIITA_WORK") or Path(__file__).resolve().parents[1] / "work")
BASE = WORK.expanduser().resolve() / "06_pbmc"
OUT_DIR = BASE / "output/pdf"
PAGE_SIZE = 40 * mm

OUTPUT_NAMES = {
    "A": "Fig7A_GSEA_MAPK_nuclear_targets_40mm.pdf",
    "B": "Fig7B_GSEA_IFNG_signaling_40mm.pdf",
    "C": "Fig7C_GSEA_Cell_cycle_40mm.pdf",
}


def set_hex_fill(pdf: canvas.Canvas, value: str) -> None:
    pdf.setFillColor(HexColor(value))


def set_hex_stroke(pdf: canvas.Canvas, value: str) -> None:
    pdf.setStrokeColor(HexColor(value))


def rgb255(value: tuple[int, int, int]) -> Color:
    return Color(value[0] / 255, value[1] / 255, value[2] / 255)


def text_width(pdf: canvas.Canvas, text: str, font_name: str, size: float) -> float:
    return pdf.stringWidth(text, font_name, size)


def centered_text(pdf: canvas.Canvas, x: float, y: float, text: str, font_name: str, size: float) -> None:
    pdf.setFont(font_name, size)
    pdf.drawString(x - text_width(pdf, text, font_name, size) / 2, y, text)


def draw_wrapped_centered(
    pdf: canvas.Canvas,
    center_x: float,
    first_y: float,
    words: list[str],
    max_width: float,
    font_name: str,
    size: float,
    leading: float,
) -> None:
    lines: list[str] = []
    current = ""
    for word in words:
        candidate = word if not current else f"{current}  {word}"
        if current and text_width(pdf, candidate, font_name, size) > max_width:
            lines.append(current)
            current = word
        else:
            current = candidate
    if current:
        lines.append(current)
    for index, line in enumerate(lines[:2]):
        centered_text(pdf, center_x, first_y - index * leading, line, font_name, size)


def draw_vector_gsea(data: dict, ranked_scores: np.ndarray, output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    pdf = canvas.Canvas(str(output), pagesize=(PAGE_SIZE, PAGE_SIZE), pageCompression=1)
    pdf.setTitle(f"GSEA - {data['short_title']}")
    pdf.setSubject("CIITA-OE versus NC peripheral-blood transcriptome")
    pdf.setAuthor("CIITA manuscript analysis")

    dark, muted, grid, pale = "#18212B", "#5F6873", "#D9DEE4", "#F4F6F8"
    color = data["color"]
    left, right = 12.5, PAGE_SIZE - 3.6

    # Header and title.
    set_hex_fill(pdf, color)
    pdf.roundRect(3.0, PAGE_SIZE - 10.0, 7.0, 7.0, 1.3, stroke=0, fill=1)
    pdf.setFillColorRGB(1, 1, 1)
    centered_text(pdf, 6.5, PAGE_SIZE - 8.1, data["panel"], "Helvetica-Bold", 4.7)
    set_hex_fill(pdf, dark)
    pdf.setFont("Helvetica-Bold", 6.4)
    pdf.drawString(12.0, PAGE_SIZE - 8.1, data["short_title"])
    set_hex_fill(pdf, color)
    pdf.setFont("Helvetica-Bold", 3.8)
    pdf.drawString(3.2, PAGE_SIZE - 14.1, data["program"])
    set_hex_fill(pdf, muted)
    pdf.setFont("Helvetica", 3.75)
    pdf.drawRightString(
        PAGE_SIZE - 3.5,
        PAGE_SIZE - 14.1,
        f"NES {data['nes']:.2f} | P<0.001 | FDR q {data['fdr']:.3f}",
    )

    # Running enrichment score plot.
    plot_top, plot_bottom = PAGE_SIZE - 21.5, 48.0
    plot_width, plot_height = right - left, plot_top - plot_bottom
    curve = data["curve"]
    n = data["n_genes"]
    y_min = min(-0.06, float(curve.min()) * 1.12)
    y_max_raw = float(curve.max()) * 1.10
    y_max = np.ceil(y_max_raw * 10) / 10

    def px(rank: float) -> float:
        return left + rank / n * plot_width

    def py(value: float) -> float:
        return plot_bottom + (value - y_min) / (y_max - y_min) * plot_height

    set_hex_fill(pdf, muted)
    pdf.setFont("Helvetica", 3.5)
    pdf.drawString(left, plot_top + 1.5, "Running ES")
    for frac in (0.0, 0.5, 1.0):
        value = y_min + frac * (y_max - y_min)
        y = py(value)
        set_hex_stroke(pdf, grid)
        pdf.setLineWidth(0.35)
        pdf.line(left, y, right, y)
        set_hex_fill(pdf, muted)
        pdf.setFont("Helvetica", 3.0)
        pdf.drawRightString(left - 1.2, y - 1.0, f"{value:.1f}")
    set_hex_stroke(pdf, "#8B949E")
    pdf.setLineWidth(0.55)
    pdf.line(left, py(0.0), right, py(0.0))

    path = pdf.beginPath()
    path.moveTo(px(0), py(float(curve[0])))
    sample_ranks = np.unique(np.linspace(1, n, 900).astype(int))
    for rank in sample_ranks:
        path.lineTo(px(int(rank)), py(float(curve[int(rank)])))
    set_hex_stroke(pdf, color)
    pdf.setLineWidth(1.15)
    pdf.setLineJoin(1)
    pdf.drawPath(path, stroke=1, fill=0)

    peak_rank = int(np.argmax(curve))
    peak_x, peak_y = px(peak_rank), py(float(curve[peak_rank]))
    set_hex_fill(pdf, color)
    pdf.circle(peak_x, peak_y, 1.15, stroke=0, fill=1)
    pdf.setFont("Helvetica-Bold", 3.7)
    label_x = min(peak_x + 2.0, right - 14.0)
    label_y = min(peak_y + 2.2, plot_top - 1.0)
    pdf.drawString(label_x, label_y, f"ES {data['es']:.2f}")

    # Hit ticks: leading-edge hits in pathway color, other hits in gray.
    hit_bottom, hit_top = 38.5, 44.5
    set_hex_fill(pdf, pale)
    pdf.rect(left, hit_bottom, plot_width, hit_top - hit_bottom, stroke=0, fill=1)
    set_hex_fill(pdf, muted)
    pdf.setFont("Helvetica", 3.1)
    pdf.drawString(left, hit_top + 0.9, f"Gene-set hits (n={data['size']})")
    for hit in data["hits"].itertuples(index=False):
        set_hex_stroke(pdf, color if hit.core else "#AAB2BC")
        pdf.setLineWidth(0.38 if hit.core else 0.16)
        x = px(hit.rank)
        pdf.line(x, hit_bottom + 0.35, x, hit_top - 0.35)

    # Ranked metric color strip.
    strip_bottom, strip_top = 31.2, 35.7
    segments = 160
    max_abs = float(np.quantile(np.abs(ranked_scores), 0.995))
    for segment in range(segments):
        idx = min(n - 1, int(segment / (segments - 1) * (n - 1)))
        pdf.setFillColor(rgb255(metric_color(float(ranked_scores[idx]), max_abs)))
        x0 = left + segment / segments * plot_width
        x1 = left + (segment + 1) / segments * plot_width
        pdf.rect(x0, strip_bottom, x1 - x0 + 0.05, strip_top - strip_bottom, stroke=0, fill=1)
    pdf.setFillColor(HexColor("#A42D38"))
    pdf.setFont("Helvetica-Bold", 3.7)
    pdf.drawString(left, 27.2, "CIITA-OE")
    pdf.setFillColor(HexColor("#315F8A"))
    pdf.drawRightString(right, 27.2, "NC")
    set_hex_fill(pdf, muted)
    centered_text(pdf, (left + right) / 2, 27.2, "Ranked genes", "Helvetica", 3.3)

    # Leading-edge genes; text remains a native PDF text object.
    set_hex_fill(pdf, dark)
    pdf.setFont("Helvetica-Bold", 3.8)
    pdf.drawString(3.2, 20.7, "Leading edge")
    set_hex_fill(pdf, pale)
    pdf.roundRect(3.2, 5.0, PAGE_SIZE - 6.4, 13.7, 1.3, stroke=0, fill=1)
    set_hex_fill(pdf, color)
    gene_tokens = [gene if index == 0 else f"- {gene}" for index, gene in enumerate(data["leading_genes"])]
    draw_wrapped_centered(
        pdf,
        PAGE_SIZE / 2,
        12.7,
        gene_tokens,
        PAGE_SIZE - 11.0,
        "Helvetica-Bold",
        3.8,
        4.7,
    )

    pdf.showPage()
    pdf.save()


def main() -> None:
    ranked, report = load_inputs()
    pathways = [build_pathway(item, ranked, report) for item in PATHWAYS]
    scores = ranked["SCORE"].to_numpy(dtype=float)
    for data in pathways:
        output = OUT_DIR / OUTPUT_NAMES[data["panel"]]
        draw_vector_gsea(data, scores, output)
        print(output)


if __name__ == "__main__":
    main()
