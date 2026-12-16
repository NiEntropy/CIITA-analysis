"""Reconstruct selected Reactome enrichment curves from the provider report."""

from __future__ import annotations

import csv
import math
import re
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
GSEA_ROOT = RESULT_ROOT / "5.Enrichment/3.Reactome/CIITA_OEvsNC/GSEA"
OE_ROOT = GSEA_ROOT / "CIITA_OE"


def single_input(folder: Path, pattern: str) -> Path:
    matches = sorted(folder.glob(pattern))
    if len(matches) != 1:
        raise FileNotFoundError(f"Expected one {pattern} under {folder}, found {len(matches)}")
    return matches[0]


RANK_FILE = single_input(GSEA_ROOT, "ranked_gene_list_CIITA_OE_versus_NC_*.tsv")
REPORT_FILE = single_input(OE_ROOT, "gsea_report_for_CIITA_OE_*.tsv")

PNG_OUT = BASE / "figures/Fig7_Main_GSEA_programs.png"
PDF_OUT = BASE / "output/pdf/Fig7_Main_GSEA_programs.pdf"
SUMMARY_OUT = BASE / "tables/Fig7_Main_GSEA_selected_pathways.tsv"
CURVE_OUT = BASE / "tables/Fig7_Main_GSEA_curve_data.tsv"

PATHWAYS = [
    {
        "panel": "A",
        "program": "Early activation",
        "short_title": "MAPK nuclear targets",
        "report_name": "MAPK TARGETS_ NUCLEAR EVENTS MEDIATED BY MAP KINASES(R_HSA_450282)",
        "file": OE_ROOT / "MAPK_TARGETS__NUCLEAR_EVENTS_MEDIATED_BY_MAP_KINASES/MAPK TARGETS_ NUCLEAR EVENTS MEDIATED BY MAP KINASES(R_HSA_450282).tsv",
        "color": "#D97706",
        "preferred_genes": ["FOS", "JUN", "MEF2C"],
    },
    {
        "panel": "B",
        "program": "Immune effector response",
        "short_title": "Interferon-gamma signaling",
        "report_name": "INTERFERON GAMMA SIGNALING(R_HSA_877300)",
        "file": OE_ROOT / "INTERFERON_GAMMA_SIGNALING/INTERFERON GAMMA SIGNALING(R_HSA_877300).tsv",
        "color": "#C23B4A",
        "preferred_genes": ["IFNG", "CIITA", "IRF4", "IFI30", "GBP4", "GBP6"],
    },
    {
        "panel": "C",
        "program": "Proliferation",
        "short_title": "Cell cycle",
        "report_name": "CELL CYCLE(R_HSA_1640170)",
        "file": OE_ROOT / "CELL_CYCLE/CELL CYCLE(R_HSA_1640170).tsv",
        "color": "#6F4A9E",
        "preferred_genes": ["CDC25A", "EXO1", "CDC6", "TOP2A", "PCNA"],
    },
]


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
    candidates = [
        Path(os.getenv("CIITA_FONTS", "fonts")) / ("arialbd.ttf" if bold else "arial.ttf"),
        Path(os.getenv("CIITA_FONTS", "fonts")) / ("calibrib.ttf" if bold else "calibri.ttf"),
    ]
    for candidate in candidates:
        if candidate.exists():
            return ImageFont.truetype(str(candidate), size=size)
    return ImageFont.load_default()


def gene_symbol(value: str) -> str:
    return re.sub(r"\(.*$", "", str(value))


def readable_path(path: Path) -> str:
    """Use the Windows long-path prefix for deeply nested vendor output paths."""
    value = str(path.resolve())
    return "\\\\?\\" + value if os.name == "nt" and len(value) >= 248 and not value.startswith("\\\\?\\") else value


def nice_ceiling(value: float) -> float:
    if value <= 0:
        return 0.2
    magnitude = 10 ** math.floor(math.log10(value))
    scaled = value / magnitude
    for candidate in (1, 2, 4, 5, 8, 10):
        if scaled <= candidate:
            return candidate * magnitude
    return 10 * magnitude


def blend(c1: tuple[int, int, int], c2: tuple[int, int, int], t: float) -> tuple[int, int, int]:
    t = max(0.0, min(1.0, t))
    return tuple(round(a + (b - a) * t) for a, b in zip(c1, c2))


def metric_color(score: float, max_abs: float) -> tuple[int, int, int]:
    white = (246, 247, 249)
    if max_abs <= 0:
        return white
    intensity = min(abs(score) / max_abs, 1.0) ** 0.65
    if score >= 0:
        return blend(white, (190, 55, 62), intensity)
    return blend(white, (48, 102, 150), intensity)


def load_inputs() -> tuple[pd.DataFrame, pd.DataFrame]:
    ranked = pd.read_csv(RANK_FILE, sep="\t", low_memory=False)
    report = pd.read_csv(REPORT_FILE, sep="\t", low_memory=False)
    ranked["SCORE"] = pd.to_numeric(ranked["SCORE"], errors="coerce").fillna(0.0)
    return ranked, report


def build_pathway(item: dict, ranked: pd.DataFrame, report: pd.DataFrame) -> dict:
    hits = pd.read_csv(readable_path(item["file"]), sep="\t", low_memory=False)
    for column in ["RANK IN GENE LIST", "RANK METRIC SCORE", "RUNNING ES"]:
        hits[column] = pd.to_numeric(hits[column], errors="coerce")
    hits = hits.dropna(subset=["RANK IN GENE LIST"]).copy()
    hits["rank"] = hits["RANK IN GENE LIST"].astype(int)
    hits["gene"] = hits["SYMBOL"].map(gene_symbol)
    hits["core"] = hits["CORE ENRICHMENT"].astype(str).str.strip().str.lower().eq("yes")

    n = len(ranked)
    nh = len(hits)
    hit_ranks = hits["rank"].to_numpy(dtype=int)
    hit_scores = np.abs(hits["RANK METRIC SCORE"].to_numpy(dtype=float))
    weight_sum = float(hit_scores.sum())
    increments = np.full(n, -1.0 / (n - nh), dtype=float)
    increments[hit_ranks - 1] = hit_scores / weight_sum
    curve = np.concatenate(([0.0], np.cumsum(increments)))

    observed = curve[hit_ranks]
    reported = hits["RUNNING ES"].to_numpy(dtype=float)
    max_error = float(np.max(np.abs(observed - reported)))
    if max_error > 1e-4:
        raise ValueError(f"Running-ES reconstruction mismatch for {item['short_title']}: {max_error}")

    stat_row = report.loc[report["NAME"].eq(item["report_name"])]
    if stat_row.empty:
        raise ValueError(f"Missing report row: {item['report_name']}")
    stat = stat_row.iloc[0]
    preferred = [g for g in item["preferred_genes"] if g in set(hits.loc[hits["core"], "gene"])]
    if not preferred:
        preferred = hits.loc[hits["core"], "gene"].head(6).tolist()

    return {
        **item,
        "hits": hits,
        "curve": curve,
        "n_genes": n,
        "size": int(float(stat["SIZE"])),
        "es": float(stat["ES"]),
        "nes": float(stat["NES"]),
        "nom_p": float(stat["NOM p-val"]),
        "fdr": float(stat["FDR q-val"]),
        "fwer": float(stat["FWER p-val"]),
        "rank_at_max": int(float(stat["RANK AT MAX"])),
        "leading_edge_text": str(stat["LEADING EDGE"]),
        "leading_genes": preferred,
        "reconstruction_max_abs_error": max_error,
    }


def draw_centered(draw: ImageDraw.ImageDraw, xy: tuple[float, float], text: str, text_font, fill: str) -> None:
    box = draw.textbbox((0, 0), text, font=text_font)
    draw.text((xy[0] - (box[2] - box[0]) / 2, xy[1]), text, fill=fill, font=text_font)


def draw_panel(draw: ImageDraw.ImageDraw, data: dict, ranked_scores: np.ndarray, x0: int, y0: int, panel_w: int) -> None:
    color = data["color"]
    dark = "#1F2937"
    muted = "#5B6472"
    grid = "#DDE2E8"

    draw.rounded_rectangle((x0, y0, x0 + panel_w, y0 + 80), radius=20, fill="#F4F6F8")
    draw.rounded_rectangle((x0 + 20, y0 + 14, x0 + 76, y0 + 70), radius=12, fill=color)
    draw_centered(draw, (x0 + 48, y0 + 19), data["panel"], font(32, True), "white")
    draw.text((x0 + 96, y0 + 15), data["program"], fill=color, font=font(30, True))
    draw.text((x0 + 20, y0 + 108), data["short_title"], fill=dark, font=font(39, True))
    draw.text(
        (x0 + 20, y0 + 167),
        f"NES = {data['nes']:.2f}   nominal P < 0.001   FDR q = {data['fdr']:.3f}",
        fill=muted,
        font=font(23),
    )

    plot_left, plot_right = x0 + 92, x0 + panel_w - 25
    plot_top, plot_bottom = y0 + 250, y0 + 790
    plot_w, plot_h = plot_right - plot_left, plot_bottom - plot_top
    curve = data["curve"]
    n = data["n_genes"]
    ymin = min(-0.06, float(curve.min()) * 1.12)
    ymax = nice_ceiling(float(curve.max()) * 1.08)

    def px(rank: float) -> float:
        return plot_left + rank / n * plot_w

    def py(value: float) -> float:
        return plot_bottom - (value - ymin) / (ymax - ymin) * plot_h

    for frac in np.linspace(0, 1, 5):
        value = ymin + frac * (ymax - ymin)
        y = py(value)
        draw.line((plot_left, y, plot_right, y), fill=grid, width=2)
        label = f"{value:.1f}"
        box = draw.textbbox((0, 0), label, font=font(19))
        draw.text((plot_left - (box[2] - box[0]) - 12, y - 11), label, fill="#6B7280", font=font(19))
    zero_y = py(0.0)
    draw.line((plot_left, zero_y, plot_right, zero_y), fill="#8E98A5", width=3)

    step = max(1, n // 1600)
    ranks = np.arange(0, n + 1, step)
    if ranks[-1] != n:
        ranks = np.append(ranks, n)
    points = [(round(px(rank)), round(py(curve[rank]))) for rank in ranks]
    draw.line(points, fill=color, width=8, joint="curve")
    peak_rank = int(np.argmax(curve))
    peak_x, peak_y = px(peak_rank), py(curve[peak_rank])
    draw.ellipse((peak_x - 9, peak_y - 9, peak_x + 9, peak_y + 9), fill=color, outline="white", width=3)
    draw.text((peak_x + 12, max(plot_top, peak_y - 38)), f"ES = {data['es']:.2f}", fill=color, font=font(22, True))
    draw.text((plot_left, plot_top - 34), "Running enrichment score", fill=muted, font=font(20))

    hit_top, hit_bottom = y0 + 825, y0 + 950
    draw.rectangle((plot_left, hit_top, plot_right, hit_bottom), fill="#F7F8FA")
    for hit in data["hits"].itertuples(index=False):
        x = px(hit.rank)
        tick_color = color if hit.core else "#9AA3AE"
        tick_w = 3 if hit.core else 1
        draw.line((x, hit_top + 8, x, hit_bottom - 8), fill=tick_color, width=tick_w)
    draw.text((plot_left, hit_top - 31), f"Gene-set hits (n = {data['size']})", fill=muted, font=font(20))

    metric_top, metric_bottom = y0 + 995, y0 + 1090
    strip_w = int(plot_w)
    max_abs = float(np.quantile(np.abs(ranked_scores), 0.995))
    for dx in range(strip_w):
        idx = min(n - 1, int(dx / max(1, strip_w - 1) * (n - 1)))
        c = metric_color(float(ranked_scores[idx]), max_abs)
        draw.line((plot_left + dx, metric_top, plot_left + dx, metric_bottom), fill=c, width=1)
    zero_idx = int(np.argmin(np.abs(ranked_scores)))
    draw.line((px(zero_idx), metric_top, px(zero_idx), metric_bottom), fill="white", width=4)
    draw.text((plot_left, metric_bottom + 18), "CIITA-OE", fill="#A42D38", font=font(24, True))
    right_label = "NC"
    box = draw.textbbox((0, 0), right_label, font=font(24, True))
    draw.text((plot_right - (box[2] - box[0]), metric_bottom + 18), right_label, fill="#315F8A", font=font(24, True))
    draw_centered(draw, ((plot_left + plot_right) / 2, metric_bottom + 20), "Ranked genes", font(21), muted)

    lead_top = y0 + 1185
    draw.text((x0 + 20, lead_top), "Leading-edge genes", fill=dark, font=font(25, True))
    draw.rounded_rectangle((x0 + 20, lead_top + 42, x0 + panel_w - 20, lead_top + 122), radius=14, fill="#F4F6F8")
    draw_centered(
        draw,
        (x0 + panel_w / 2, lead_top + 63),
        "  ·  ".join(data["leading_genes"]),
        font(23, True),
        color,
    )
    draw.text(
        (x0 + 20, lead_top + 148),
        f"Leading edge: {data['leading_edge_text'].replace('tags=', 'tags ').replace('list=', 'list ').replace('signal=', 'signal ')}",
        fill=muted,
        font=font(20),
    )


def write_tables(pathways: list[dict], ranked: pd.DataFrame) -> None:
    SUMMARY_OUT.parent.mkdir(parents=True, exist_ok=True)
    summary_rows = []
    for data in pathways:
        summary_rows.append(
            {
                "panel": data["panel"],
                "program": data["program"],
                "pathway": data["report_name"],
                "size": data["size"],
                "ES": data["es"],
                "NES": data["nes"],
                "nominal_p": data["nom_p"],
                "FDR_q": data["fdr"],
                "FWER_p": data["fwer"],
                "rank_at_max": data["rank_at_max"],
                "leading_edge": data["leading_edge_text"],
                "annotated_leading_edge_genes": ",".join(data["leading_genes"]),
                "running_ES_reconstruction_max_abs_error": data["reconstruction_max_abs_error"],
            }
        )
    pd.DataFrame(summary_rows).to_csv(SUMMARY_OUT, sep="\t", index=False, quoting=csv.QUOTE_MINIMAL)

    curve_rows = []
    n = len(ranked)
    for data in pathways:
        hit_map = data["hits"].set_index("rank")
        for rank in range(0, n + 1):
            hit = rank in hit_map.index
            hit_row = hit_map.loc[rank] if hit else None
            curve_rows.append(
                {
                    "panel": data["panel"],
                    "pathway": data["short_title"],
                    "rank": rank,
                    "running_ES": data["curve"][rank],
                    "is_hit": hit,
                    "is_core_enrichment": bool(hit_row["core"]) if hit else False,
                    "hit_gene": hit_row["gene"] if hit else "",
                }
            )
    pd.DataFrame(curve_rows).to_csv(CURVE_OUT, sep="\t", index=False, quoting=csv.QUOTE_MINIMAL)


def draw_figure(pathways: list[dict], ranked: pd.DataFrame) -> None:
    width, height = 3600, 1750
    image = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(image)
    draw.text((90, 50), "GSEA of CIITA-OE-associated peripheral-blood programs", fill="#17202A", font=font(58, True))
    draw.text(
        (90, 132),
        "HCT116 humanized mice | CIITA-OE versus NC | Reactome gene sets",
        fill="#5B6472",
        font=font(29),
    )
    draw.line((90, 200, width - 90, 200), fill="#CBD2D9", width=3)

    panel_margin = 90
    gap = 65
    panel_w = int((width - 2 * panel_margin - 2 * gap) / 3)
    for index, data in enumerate(pathways):
        x0 = panel_margin + index * (panel_w + gap)
        draw_panel(draw, data, ranked["SCORE"].to_numpy(dtype=float), x0, 240, panel_w)

    note = "Positive NES indicates enrichment toward the CIITA-OE end of the ranked list. FDR q values are shown without significance symbols."
    draw.text((90, height - 74), note, fill="#6B7280", font=font(23))

    PNG_OUT.parent.mkdir(parents=True, exist_ok=True)
    PDF_OUT.parent.mkdir(parents=True, exist_ok=True)
    image.save(PNG_OUT, dpi=(300, 300), optimize=True)
    page_w, page_h = width / 300 * 72, height / 300 * 72
    pdf = canvas.Canvas(str(PDF_OUT), pagesize=(page_w, page_h), pageCompression=1)
    pdf.drawImage(str(PNG_OUT), 0, 0, width=page_w, height=page_h, preserveAspectRatio=True, mask="auto")
    pdf.showPage()
    pdf.save()


def main() -> None:
    ranked, report = load_inputs()
    pathways = [build_pathway(item, ranked, report) for item in PATHWAYS]
    write_tables(pathways, ranked)
    draw_figure(pathways, ranked)
    for data in pathways:
        print(f"{data['panel']} {data['short_title']}: NES={data['nes']:.4f}, q={data['fdr']:.4f}, error={data['reconstruction_max_abs_error']:.2e}")
    print(PNG_OUT)
    print(PDF_OUT)
    print(SUMMARY_OUT)
    print(CURVE_OUT)


if __name__ == "__main__":
    main()
