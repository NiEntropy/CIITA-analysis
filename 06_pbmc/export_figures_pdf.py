"""Convert PBMC raster figures to individual and combined PDF files."""

import os
from pathlib import Path

from PIL import Image
from reportlab.pdfgen import canvas


# Keep all study data and generated files outside the source directories.
WORK = Path(os.environ.get("CIITA_WORK") or Path(__file__).resolve().parents[1] / "work")
BASE = WORK.expanduser().resolve() / "06_pbmc"
FIGURES = BASE / "figures"
OUTPUT = BASE / "output" / "pdf"

FIGURE_NAMES = [
    "Fig1_TRB_diversity_summary.png",
    "Fig2_TRB_rank_abundance.png",
    "Fig3_TRB_clonal_size.png",
    "Fig4_TCR_Vgene_usage_heatmap.png",
    "Fig5_TRB_overlap_heatmaps.png",
]


def page_size_points(image_path: Path) -> tuple[float, float]:
    with Image.open(image_path) as image:
        dpi = image.info.get("dpi", (300, 300))
        dpi_x = float(dpi[0] or 300)
        dpi_y = float(dpi[1] or 300)
        return image.width / dpi_x * 72.0, image.height / dpi_y * 72.0


def export_single(image_path: Path, pdf_path: Path) -> None:
    width, height = page_size_points(image_path)
    pdf = canvas.Canvas(str(pdf_path), pagesize=(width, height), pageCompression=1)
    pdf.drawImage(str(image_path), 0, 0, width=width, height=height, preserveAspectRatio=True, mask="auto")
    pdf.showPage()
    pdf.save()


def export_combined(image_paths: list[Path], pdf_path: Path) -> None:
    first_size = page_size_points(image_paths[0])
    pdf = canvas.Canvas(str(pdf_path), pagesize=first_size, pageCompression=1)
    for image_path in image_paths:
        width, height = page_size_points(image_path)
        pdf.setPageSize((width, height))
        pdf.drawImage(str(image_path), 0, 0, width=width, height=height, preserveAspectRatio=True, mask="auto")
        pdf.showPage()
    pdf.save()


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    images = [FIGURES / name for name in FIGURE_NAMES]
    missing = [str(path) for path in images if not path.exists()]
    if missing:
        raise FileNotFoundError("Missing source figure(s): " + ", ".join(missing))
    for image_path in images:
        export_single(image_path, OUTPUT / f"{image_path.stem}.pdf")
    export_combined(images, OUTPUT / "TCR_repertoire_all_figures.pdf")
    for path in sorted(OUTPUT.glob("*.pdf")):
        print(path)


if __name__ == "__main__":
    main()
