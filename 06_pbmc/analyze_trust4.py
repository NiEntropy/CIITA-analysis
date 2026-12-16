"""Summarize TRUST4 clonotypes, repertoire diversity and overlap across PBMC samples."""

from __future__ import annotations

import itertools
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont


# Keep all study data and generated files outside the source directories.
WORK = Path(os.environ.get("CIITA_WORK") or Path(__file__).resolve().parents[1] / "work")
BASE = WORK.expanduser().resolve() / "06_pbmc"
RAW = BASE / "raw"
TABLES = BASE / "tables"
FIGURES = BASE / "figures"
SAMPLES = ["NC1", "NC2", "NC3", "CIITA_OE1", "CIITA_OE2", "CIITA_OE3"]
GROUP = {s: ("CIITA-OE" if s.startswith("CIITA_OE") else "NC") for s in SAMPLES}
LOCI = ["TRA", "TRB", "TRG", "TRD"]
BLUE = "#4C78A8"
RED = "#E45756"
GREY = "#B9BEC7"


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
    choices = [
        Path(os.getenv("CIITA_FONTS", "fonts")) / ("arialbd.ttf" if bold else "arial.ttf"),
        Path(os.getenv("CIITA_FONTS", "fonts")) / ("calibrib.ttf" if bold else "calibri.ttf"),
    ]
    for path in choices:
        if path.exists():
            return ImageFont.truetype(str(path), size=size)
    return ImageFont.load_default()


def strip_allele(series: pd.Series) -> pd.Series:
    return series.fillna("").astype(str).str.replace(r"\*.*$", "", regex=True)


def gini(values: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    values = values[values >= 0]
    if values.size == 0 or values.sum() == 0:
        return float("nan")
    values = np.sort(values)
    n = values.size
    return float((2 * np.dot(np.arange(1, n + 1), values) / (n * values.sum())) - (n + 1) / n)


def diversity_metrics(counts: np.ndarray) -> dict[str, float]:
    counts = np.asarray(counts, dtype=float)
    counts = counts[counts > 0]
    total = counts.sum()
    richness = len(counts)
    p = counts / total
    shannon = float(-(p * np.log(p)).sum())
    pielou = float(shannon / math.log(richness)) if richness > 1 else 0.0
    sorted_p = np.sort(p)[::-1]
    cumulative = np.cumsum(sorted_p)
    d50_n = int(np.searchsorted(cumulative, 0.5) + 1)
    return {
        "read_count": int(total),
        "richness": richness,
        "shannon": shannon,
        "pielou_evenness": pielou,
        "clonality_1_minus_pielou": 1.0 - pielou,
        "simpson_diversity": 1.0 - float((p**2).sum()),
        "inverse_simpson": 1.0 / float((p**2).sum()),
        "gini": gini(counts),
        "top1_fraction": float(sorted_p[:1].sum()),
        "top10_fraction": float(sorted_p[:10].sum()),
        "d50_clone_count": d50_n,
        "d50_fraction_of_clones": d50_n / richness,
    }


def rarefy(counts: np.ndarray, depth: int, iterations: int = 250, seed: int = 20260903) -> dict[str, float]:
    counts = np.asarray(counts, dtype=np.int64)
    if counts.sum() < depth:
        raise ValueError("Rarefaction depth exceeds sample read count")
    rng = np.random.default_rng(seed)
    richness = []
    shannon = []
    for _ in range(iterations):
        draw = rng.multivariate_hypergeometric(counts, depth)
        draw = draw[draw > 0]
        p = draw / draw.sum()
        richness.append(len(draw))
        shannon.append(float(-(p * np.log(p)).sum()))
    return {
        "rarefaction_depth": depth,
        "rarefied_richness_mean": float(np.mean(richness)),
        "rarefied_richness_sd": float(np.std(richness, ddof=1)),
        "rarefied_shannon_mean": float(np.mean(shannon)),
        "rarefied_shannon_sd": float(np.std(shannon, ddof=1)),
    }


def exact_permutation_p(values: dict[str, float]) -> tuple[float, float]:
    oe = [s for s in SAMPLES if GROUP[s] == "CIITA-OE"]
    nc = [s for s in SAMPLES if GROUP[s] == "NC"]
    observed = float(np.mean([values[s] for s in oe]) - np.mean([values[s] for s in nc]))
    diffs = []
    for chosen in itertools.combinations(SAMPLES, 3):
        chosen = set(chosen)
        other = [s for s in SAMPLES if s not in chosen]
        diffs.append(np.mean([values[s] for s in chosen]) - np.mean([values[s] for s in other]))
    p = sum(abs(x) >= abs(observed) - 1e-12 for x in diffs) / len(diffs)
    return observed, p


def _beta_continued_fraction(a: float, b: float, x: float) -> float:
    """Continued fraction used for the regularized incomplete beta function."""
    max_iter, eps, fpmin = 500, 3e-14, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    d = fpmin if abs(d) < fpmin else d
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        d = fpmin if abs(d) < fpmin else d
        c = 1.0 + aa / c
        c = fpmin if abs(c) < fpmin else c
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        d = fpmin if abs(d) < fpmin else d
        c = 1.0 + aa / c
        c = fpmin if abs(c) < fpmin else c
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def _regularized_beta(a: float, b: float, x: float) -> float:
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    bt = math.exp(
        math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
        + a * math.log(x) + b * math.log1p(-x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _beta_continued_fraction(a, b, x) / a
    return 1.0 - bt * _beta_continued_fraction(b, a, 1.0 - x) / b


def ordinary_unpaired_t_test(a: pd.Series, b: pd.Series) -> tuple[float, int, float]:
    """Two-sided Student unpaired t test with pooled variance, matching Prism."""
    x = np.asarray(a, dtype=float)
    y = np.asarray(b, dtype=float)
    n1, n2 = len(x), len(y)
    df = n1 + n2 - 2
    pooled_var = ((n1 - 1) * x.var(ddof=1) + (n2 - 1) * y.var(ddof=1)) / df
    t_stat = (x.mean() - y.mean()) / math.sqrt(pooled_var * (1.0 / n1 + 1.0 / n2))
    beta_x = df / (df + t_stat * t_stat)
    p_two_sided = _regularized_beta(df / 2.0, 0.5, beta_x)
    return float(t_stat), int(df), float(p_two_sided)


def load_data() -> tuple[pd.DataFrame, pd.DataFrame]:
    depth_files = list((BASE / "provider").glob("1.QC/4.Stat/data_table.xls"))
    depth = {}
    if depth_files:
        depth_df = pd.read_csv(depth_files[0], sep="\t")
        depth = depth_df.set_index("sample")[["raw_reads", "clean_reads"]].to_dict("index")
    filtered = []
    qc = []
    for sample in SAMPLES:
        path = RAW / f"{sample}_airr.tsv"
        if not path.exists():
            raise FileNotFoundError(path)
        raw = pd.read_csv(path, sep="\t", low_memory=False)
        raw["consensus_count"] = pd.to_numeric(raw["consensus_count"], errors="coerce").fillna(0).astype(int)
        raw["sample"] = sample
        raw["group"] = GROUP[sample]
        raw["v_gene"] = strip_allele(raw["v_call"])
        raw["j_gene"] = strip_allele(raw["j_call"])
        raw["cdr3aa"] = raw["junction_aa"].fillna("").astype(str)
        is_tcr = raw["locus"].isin(LOCI)
        productive = raw["productive"].astype(str).str.upper().eq("T")
        clear_cdr3 = raw["cdr3aa"].ne("") & ~raw["cdr3aa"].str.contains(r"[?_\*]", regex=True)
        keep = raw[is_tcr & productive & clear_cdr3].copy()
        complete = keep["complete_vdj"].astype(str).str.upper().eq("T")
        for locus in LOCI:
            sub_raw = raw[raw["locus"].eq(locus)]
            sub_keep = keep[keep["locus"].eq(locus)]
            qc.append({
                "sample": sample,
                "group": GROUP[sample],
                "locus": locus,
                "raw_reads_reported": depth.get(sample, {}).get("raw_reads", np.nan),
                "clean_reads_reported": depth.get(sample, {}).get("clean_reads", np.nan),
                "all_assemblies": len(sub_raw),
                "productive_clear_cdr3_assemblies": len(sub_keep),
                "productive_clear_cdr3_reads": int(sub_keep["consensus_count"].sum()),
                "productive_cdr3_support_per_million_raw_reads": (
                    float(sub_keep["consensus_count"].sum()) / float(depth[sample]["raw_reads"]) * 1e6
                    if sample in depth else np.nan
                ),
                "complete_vdj_productive_assemblies": int((complete & keep["locus"].eq(locus)).sum()),
            })
        filtered.append(keep)
    return pd.concat(filtered, ignore_index=True), pd.DataFrame(qc)


def aggregate_clones(filtered: pd.DataFrame) -> pd.DataFrame:
    keys = ["sample", "group", "locus", "cdr3aa", "v_gene", "j_gene"]
    clones = filtered.groupby(keys, dropna=False, as_index=False).agg(
        read_count=("consensus_count", "sum"),
        cdr3nt_variants=("junction", lambda x: ";".join(sorted(set(x.dropna().astype(str))))),
        any_complete_vdj=("complete_vdj", lambda x: any(str(v).upper() == "T" for v in x)),
    )
    clones["clone_id"] = clones["locus"] + "|" + clones["cdr3aa"] + "|" + clones["v_gene"] + "|" + clones["j_gene"]
    clones["frequency"] = clones.groupby(["sample", "locus"])["read_count"].transform(lambda x: x / x.sum())
    return clones.sort_values(["sample", "locus", "read_count"], ascending=[True, True, False])


def make_metrics(clones: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    rare_rows = []
    depths = {locus: int(clones[clones["locus"].eq(locus)].groupby("sample")["read_count"].sum().min()) for locus in LOCI}
    for sample in SAMPLES:
        for locus in LOCI:
            sub = clones[(clones["sample"].eq(sample)) & (clones["locus"].eq(locus))]
            if sub.empty:
                continue
            row = {"sample": sample, "group": GROUP[sample], "locus": locus}
            row.update(diversity_metrics(sub["read_count"].to_numpy()))
            rows.append(row)
            rare = {"sample": sample, "group": GROUP[sample], "locus": locus}
            rare.update(rarefy(sub["read_count"].to_numpy(), depths[locus], seed=20260903 + SAMPLES.index(sample) * 10 + LOCI.index(locus)))
            rare_rows.append(rare)
    return pd.DataFrame(rows), pd.DataFrame(rare_rows)


def make_group_summary(metrics: pd.DataFrame, rare: pd.DataFrame) -> pd.DataFrame:
    merged = metrics.merge(rare, on=["sample", "group", "locus"], how="left")
    metrics_to_test = [
        "richness", "shannon", "clonality_1_minus_pielou", "simpson_diversity",
        "gini", "top1_fraction", "top10_fraction", "d50_fraction_of_clones",
        "rarefied_richness_mean", "rarefied_shannon_mean",
    ]
    rows = []
    for locus in LOCI:
        sub = merged[merged["locus"].eq(locus)].set_index("sample")
        for metric in metrics_to_test:
            vals = sub[metric].to_dict()
            effect, p = exact_permutation_p(vals)
            nc = sub[sub["group"].eq("NC")][metric]
            oe = sub[sub["group"].eq("CIITA-OE")][metric]
            t_stat, t_df, t_p = ordinary_unpaired_t_test(oe, nc)
            rows.append({
                "locus": locus,
                "metric": metric,
                "NC_mean": nc.mean(),
                "NC_sd": nc.std(ddof=1),
                "CIITA_OE_mean": oe.mean(),
                "CIITA_OE_sd": oe.std(ddof=1),
                "difference_OE_minus_NC": effect,
                "ordinary_unpaired_t_statistic": t_stat,
                "ordinary_unpaired_t_df": t_df,
                "ordinary_unpaired_t_p_two_sided": t_p,
                "exact_permutation_p_two_sided": p,
            })
    return pd.DataFrame(rows)


def make_v_usage(clones: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    usage = clones.groupby(["sample", "group", "locus", "v_gene"], as_index=False)["read_count"].sum()
    usage["frequency"] = usage.groupby(["sample", "locus"])["read_count"].transform(lambda x: x / x.sum())
    rows = []
    for locus in LOCI:
        pivot = usage[usage["locus"].eq(locus)].pivot_table(index="v_gene", columns="sample", values="frequency", fill_value=0)
        for sample in SAMPLES:
            if sample not in pivot:
                pivot[sample] = 0.0
        for gene, x in pivot.iterrows():
            nc = x[["NC1", "NC2", "NC3"]]
            oe = x[["CIITA_OE1", "CIITA_OE2", "CIITA_OE3"]]
            rows.append({
                "locus": locus,
                "v_gene": gene,
                "NC_mean_frequency": nc.mean(),
                "CIITA_OE_mean_frequency": oe.mean(),
                "log2_ratio_OE_vs_NC": math.log2((oe.mean() + 1e-6) / (nc.mean() + 1e-6)),
                "NC_prevalence": int((nc > 0).sum()),
                "CIITA_OE_prevalence": int((oe > 0).sum()),
            })
    return usage, pd.DataFrame(rows)


def make_overlap(clones: pd.DataFrame) -> pd.DataFrame:
    clone_sets = {}
    clone_freqs = {}
    for sample in SAMPLES:
        sub = clones[(clones["sample"].eq(sample)) & (clones["locus"].eq("TRB"))]
        clone_sets[sample] = set(sub["clone_id"])
        clone_freqs[sample] = sub.set_index("clone_id")["frequency"].to_dict()
    rows = []
    for a in SAMPLES:
        for b in SAMPLES:
            union = clone_sets[a] | clone_sets[b]
            intersect = clone_sets[a] & clone_sets[b]
            jaccard = len(intersect) / len(union) if union else 0.0
            pa = np.array([clone_freqs[a].get(k, 0.0) for k in union])
            pb = np.array([clone_freqs[b].get(k, 0.0) for k in union])
            denom = float((pa**2).sum() + (pb**2).sum())
            mh = float(2 * np.dot(pa, pb) / denom) if denom else 0.0
            rows.append({"sample_a": a, "sample_b": b, "jaccard": jaccard, "morisita_horn": mh})
    return pd.DataFrame(rows)


def make_clone_recurrence(clones: pd.DataFrame) -> pd.DataFrame:
    rows = []
    trb = clones[clones["locus"].eq("TRB")]
    for clone_id, sub in trb.groupby("clone_id", sort=False):
        present = set(sub["sample"])
        nc_n = len(present & {"NC1", "NC2", "NC3"})
        oe_n = len(present & {"CIITA_OE1", "CIITA_OE2", "CIITA_OE3"})
        first = sub.iloc[0]
        row = {
            "clone_id": clone_id,
            "cdr3aa": first["cdr3aa"],
            "v_gene": first["v_gene"],
            "j_gene": first["j_gene"],
            "NC_prevalence": nc_n,
            "CIITA_OE_prevalence": oe_n,
            "n_samples": len(present),
        }
        for sample in SAMPLES:
            hit = sub[sub["sample"].eq(sample)]
            row[f"{sample}_frequency"] = float(hit["frequency"].iloc[0]) if len(hit) else 0.0
        rows.append(row)
    return pd.DataFrame(rows).sort_values(
        ["n_samples", "NC_prevalence", "CIITA_OE_prevalence"], ascending=False
    )


def make_snp_concordance() -> pd.DataFrame:
    """Pairwise RNA-SNP concordance as donor-identity QC (DP>=10, GQ>=20)."""
    vcf_files = list((BASE / "provider").glob(
        "7.SNP/1.snpsite/all_sample_SNP.vcf"
    ))
    if not vcf_files:
        return pd.DataFrame()
    samples = []
    pair = {}
    with vcf_files[0].open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
                pair = {(a, b): [0, 0] for a, b in itertools.combinations(samples, 2)}
                continue
            if line.startswith("#"):
                continue
            cols = line.rstrip().split("\t")
            fmt = cols[8].split(":")
            indexes = {key: i for i, key in enumerate(fmt)}
            calls = {}
            for sample, value in zip(samples, cols[9:]):
                fields = value.split(":")
                gt = fields[indexes["GT"]] if "GT" in indexes and indexes["GT"] < len(fields) else "./."
                dp_text = fields[indexes["DP"]] if "DP" in indexes and indexes["DP"] < len(fields) else "."
                gq_text = fields[indexes["GQ"]] if "GQ" in indexes and indexes["GQ"] < len(fields) else "."
                dp = int(dp_text) if dp_text.isdigit() else 0
                gq = float(gq_text) if gq_text not in (".", "") else 0.0
                if "." in gt or dp < 10 or gq < 20:
                    continue
                calls[sample] = "/".join(sorted(gt.replace("|", "/").split("/")))
            for a, b in itertools.combinations(samples, 2):
                if a in calls and b in calls:
                    pair[(a, b)][1] += 1
                    pair[(a, b)][0] += int(calls[a] == calls[b])
    rows = []
    for (a, b), (matches, total) in pair.items():
        rows.append({
            "sample_a": a,
            "sample_b": b,
            "shared_high_quality_sites": total,
            "genotype_concordance": matches / total if total else np.nan,
        })
    return pd.DataFrame(rows)


def draw_overlap_heatmaps(overlap: pd.DataFrame, out: Path) -> None:
    matrices = {}
    for metric in ["jaccard", "morisita_horn"]:
        matrices[metric] = overlap.pivot(index="sample_a", columns="sample_b", values=metric).loc[SAMPLES, SAMPLES]
    img = Image.new("RGB", (2300, 1260), "white")
    d = ImageDraw.Draw(img)
    d.text((90, 45), "TRB repertoire overlap", fill="#1F2937", font=font(54, True))
    d.text((90, 115), "Exact productive CDR3aa + V + J clonotypes", fill="#4B5563", font=font(28))
    for panel, (metric, title) in enumerate([("jaccard", "A  Jaccard index (presence/absence)"), ("morisita_horn", "B  Morisita-Horn index (frequency-weighted)")]):
        x0 = 250 + panel * 1120
        y0 = 320
        cell = 125
        d.text((x0 - 120, 210), title, fill="#111827", font=font(31, True))
        mat = matrices[metric]
        for j, sample in enumerate(SAMPLES):
            short = sample.replace("CIITA_", "")
            d.text((x0 + j * cell + 15, y0 - 75), short, fill="#111827", font=font(22, True))
            d.text((x0 - 155, y0 + j * cell + 42), short, fill="#111827", font=font(22, True))
        for i, a in enumerate(SAMPLES):
            for j, b in enumerate(SAMPLES):
                value = float(mat.loc[a, b])
                # Sequential white-to-navy palette.
                lo = np.array([247, 250, 252], dtype=float)
                hi = np.array([32, 76, 124], dtype=float)
                rgb = tuple(int(v) for v in lo * (1 - value) + hi * value)
                xx, yy = x0 + j * cell, y0 + i * cell
                d.rectangle((xx, yy, xx + cell - 4, yy + cell - 4), fill=rgb)
                ink = "white" if value >= 0.55 else "#111827"
                label = f"{value:.2f}" if value >= 0.01 else f"{value:.3f}"
                d.text((xx + 22, yy + 44), label, fill=ink, font=font(21, True))
        d.rectangle((x0 - 6, y0 - 6, x0 + 3 * cell - 1, y0 + 3 * cell - 1), outline=BLUE, width=7)
        d.rectangle((x0 + 3 * cell - 6, y0 + 3 * cell - 6, x0 + 6 * cell - 1, y0 + 6 * cell - 1), outline=RED, width=7)
    d.text((90, 1165), "Blue/red boxes mark within-group comparisons. Near-zero between-group overlap should be checked against donor allocation and pooling design.", fill="#6B7280", font=font(25))
    img.save(out, dpi=(300, 300))


def draw_group_dot_panels(metrics: pd.DataFrame, rare: pd.DataFrame, summary: pd.DataFrame, out: Path) -> None:
    data = metrics.merge(rare, on=["sample", "group", "locus"])
    data = data[data["locus"].eq("TRB")].set_index("sample")
    specs = [
        ("clonality_1_minus_pielou", "Clonality (1 - Pielou)"),
        ("shannon", "Shannon diversity"),
        ("top10_fraction", "Top 10 clone fraction"),
        ("rarefied_richness_mean", "Rarefied richness"),
    ]
    img = Image.new("RGB", (2400, 1550), "white")
    d = ImageDraw.Draw(img)
    d.text((90, 45), "TRB repertoire diversity and dominance", fill="#1F2937", font=font(54, True))
    d.text((90, 115), "Productive CDR3aa clonotypes reconstructed by TRUST4; points are biological samples", fill="#4B5563", font=font(28))
    panel_w, panel_h = 1090, 560
    positions = [(90, 210), (1240, 210), (90, 850), (1240, 850)]
    for idx, ((metric, title), (x0, y0)) in enumerate(zip(specs, positions)):
        vals = data[metric].to_dict()
        yvals = list(vals.values())
        ymin, ymax = min(yvals), max(yvals)
        pad = (ymax - ymin) * 0.25 or max(abs(ymax), 1.0) * 0.1
        ymin, ymax = ymin - pad, ymax + pad
        left, right, top, bottom = x0 + 150, x0 + panel_w - 60, y0 + 85, y0 + panel_h - 100
        d.text((x0 + 10, y0), chr(65 + idx), fill="#111827", font=font(34, True))
        d.text((x0 + 65, y0), title, fill="#111827", font=font(32, True))
        d.line((left, top, left, bottom), fill="#374151", width=3)
        d.line((left, bottom, right, bottom), fill="#374151", width=3)
        for t in np.linspace(ymin, ymax, 5):
            yy = bottom - (t - ymin) / (ymax - ymin) * (bottom - top)
            d.line((left, yy, right, yy), fill="#E5E7EB", width=2)
            label = f"{t:.3f}" if abs(t) < 2 else f"{t:.1f}"
            d.text((left - 125, yy - 15), label, fill="#4B5563", font=font(23))
        for gx, group in zip([left + 250, right - 250], ["NC", "CIITA-OE"]):
            color = BLUE if group == "NC" else RED
            members = [s for s in SAMPLES if GROUP[s] == group]
            for j, sample in enumerate(members):
                value = vals[sample]
                yy = bottom - (value - ymin) / (ymax - ymin) * (bottom - top)
                xx = gx + (j - 1) * 34
                d.ellipse((xx - 13, yy - 13, xx + 13, yy + 13), fill=color, outline="white", width=3)
            mean = float(np.mean([vals[s] for s in members]))
            yy = bottom - (mean - ymin) / (ymax - ymin) * (bottom - top)
            d.line((gx - 70, yy, gx + 70, yy), fill="#111827", width=7)
            d.text((gx - 55, bottom + 25), group, fill="#111827", font=font(27, True))
        p = summary[(summary["locus"].eq("TRB")) & (summary["metric"].eq(metric))]["ordinary_unpaired_t_p_two_sided"].iloc[0]
        p_label = "P < 0.0001" if p < 0.0001 else f"P = {p:.4f}"
        d.text((right - 235, top + 10), p_label, fill="#4B5563", font=font(23))
    d.text((90, 1495), "Two-sided ordinary unpaired t test; rarefaction uses the minimum productive TRB read count; n=3 per group.", fill="#6B7280", font=font(24))
    img.save(out, dpi=(300, 300))


def draw_rank_abundance(clones: pd.DataFrame, out: Path) -> None:
    img = Image.new("RGB", (2200, 1500), "white")
    d = ImageDraw.Draw(img)
    d.text((90, 45), "TRB clonotype rank-abundance", fill="#1F2937", font=font(54, True))
    d.text((90, 115), "Productive CDR3aa clonotypes; frequencies normalized within each sample", fill="#4B5563", font=font(28))
    left, right, top, bottom = 210, 2070, 220, 1290
    d.line((left, top, left, bottom), fill="#374151", width=3)
    d.line((left, bottom, right, bottom), fill="#374151", width=3)
    xmax = 3.0
    ymin, ymax = -4.0, -0.7
    for value in [1, 10, 100, 1000]:
        xx = left + math.log10(value) / xmax * (right - left)
        d.line((xx, top, xx, bottom), fill="#E5E7EB", width=2)
        d.text((xx - 20, bottom + 25), str(value), fill="#4B5563", font=font(24))
    for pct in [10, 1, 0.1, 0.01]:
        logv = math.log10(pct / 100)
        yy = bottom - (logv - ymin) / (ymax - ymin) * (bottom - top)
        d.line((left, yy, right, yy), fill="#E5E7EB", width=2)
        d.text((left - 110, yy - 14), f"{pct:g}%", fill="#4B5563", font=font(24))
    colors = {"NC1": "#2F5D8A", "NC2": "#4C78A8", "NC3": "#80A6C8", "CIITA_OE1": "#B73E3D", "CIITA_OE2": "#E45756", "CIITA_OE3": "#F08B82"}
    for sample in SAMPLES:
        sub = clones[(clones["sample"].eq(sample)) & (clones["locus"].eq("TRB"))].sort_values("frequency", ascending=False)
        pts = []
        for rank, freq in enumerate(sub["frequency"], start=1):
            if rank > 1000 or freq <= 0:
                continue
            xx = left + math.log10(rank) / xmax * (right - left)
            yy = bottom - (math.log10(freq) - ymin) / (ymax - ymin) * (bottom - top)
            pts.append((xx, yy))
        if len(pts) > 1:
            d.line(pts, fill=colors[sample], width=5)
    d.text(((left + right) // 2 - 90, bottom + 80), "Clonotype rank", fill="#111827", font=font(29, True))
    d.text((35, top + 450), "Frequency", fill="#111827", font=font(29, True))
    lx, ly = 1480, 250
    for i, sample in enumerate(SAMPLES):
        yy = ly + i * 48
        d.line((lx, yy + 15, lx + 70, yy + 15), fill=colors[sample], width=7)
        d.text((lx + 90, yy), sample, fill="#1F2937", font=font(25))
    img.save(out, dpi=(300, 300))


def draw_clonal_size(clones: pd.DataFrame, out: Path) -> None:
    categories = [
        ("Hyperexpanded (>=5%)", 0.05, 1.01, "#9B2226"),
        ("Large (1-5%)", 0.01, 0.05, "#E76F51"),
        ("Medium (0.1-1%)", 0.001, 0.01, "#F4A261"),
        ("Rare (<0.1%)", 0.0, 0.001, "#2A9D8F"),
    ]
    img = Image.new("RGB", (2100, 1450), "white")
    d = ImageDraw.Draw(img)
    d.text((90, 45), "TRB clonal-size composition", fill="#1F2937", font=font(54, True))
    d.text((90, 115), "Fraction of productive TRB reads contributed by clonotypes in each abundance class", fill="#4B5563", font=font(28))
    left, right, top, bottom = 220, 1500, 220, 1260
    d.line((left, top, left, bottom), fill="#374151", width=3)
    d.line((left, bottom, right, bottom), fill="#374151", width=3)
    for pct in range(0, 101, 20):
        yy = bottom - pct / 100 * (bottom - top)
        d.line((left, yy, right, yy), fill="#E5E7EB", width=2)
        d.text((left - 85, yy - 14), f"{pct}%", fill="#4B5563", font=font(24))
    bar_w, gap = 125, 75
    x = left + 70
    for sample in SAMPLES:
        sub = clones[(clones["sample"].eq(sample)) & (clones["locus"].eq("TRB"))]
        y = bottom
        for label, lo, hi, color in reversed(categories):
            frac = float(sub.loc[(sub["frequency"] >= lo) & (sub["frequency"] < hi), "frequency"].sum())
            h = frac * (bottom - top)
            d.rectangle((x, y - h, x + bar_w, y), fill=color, outline="white", width=2)
            y -= h
        d.text((x - 5, bottom + 25), sample.replace("CIITA_", ""), fill="#111827", font=font(22, True))
        x += bar_w + gap
    lx, ly = 1590, 320
    for i, (label, _, _, color) in enumerate(categories):
        yy = ly + i * 75
        d.rectangle((lx, yy, lx + 45, yy + 45), fill=color)
        d.text((lx + 65, yy + 5), label, fill="#1F2937", font=font(25))
    d.text((90, 1375), "NC samples are shown first, followed by CIITA-OE samples; thresholds use within-sample read frequency.", fill="#6B7280", font=font(24))
    img.save(out, dpi=(300, 300))


def diverging_color(z: float) -> tuple[int, int, int]:
    z = max(-2.0, min(2.0, z)) / 2.0
    white = np.array([247, 247, 247], dtype=float)
    target = np.array([59, 110, 164] if z < 0 else [202, 62, 62], dtype=float)
    rgb = white * (1 - abs(z)) + target * abs(z)
    return tuple(int(v) for v in rgb)


def draw_v_heatmap(usage: pd.DataFrame, diff: pd.DataFrame, out: Path) -> None:
    selected = []
    for locus in ["TRA", "TRB"]:
        dsub = diff[(diff["locus"].eq(locus)) & ((diff["NC_mean_frequency"] + diff["CIITA_OE_mean_frequency"]) / 2 >= 0.001)]
        genes = dsub.assign(abs_change=dsub["log2_ratio_OE_vs_NC"].abs()).nlargest(10, "abs_change")["v_gene"].tolist()
        selected.extend([(locus, g) for g in genes])
    matrix = []
    labels = []
    for locus, gene in selected:
        sub = usage[(usage["locus"].eq(locus)) & (usage["v_gene"].eq(gene))].set_index("sample")["frequency"]
        vals = np.array([sub.get(s, 0.0) for s in SAMPLES], dtype=float)
        z = (vals - vals.mean()) / vals.std(ddof=1) if vals.std(ddof=1) > 0 else np.zeros_like(vals)
        matrix.append(z)
        labels.append(gene)
    img = Image.new("RGB", (2050, 1650), "white")
    d = ImageDraw.Draw(img)
    d.text((90, 45), "Differential TCR V-gene usage", fill="#1F2937", font=font(54, True))
    d.text((90, 115), "Top variable TRA/TRB genes reconstructed from productive clonotypes; row Z-score of frequency", fill="#4B5563", font=font(28))
    x0, y0, cw, ch = 600, 270, 205, 58
    for j, sample in enumerate(SAMPLES):
        color = BLUE if GROUP[sample] == "NC" else RED
        d.rectangle((x0 + j * cw, y0 - 65, x0 + (j + 1) * cw - 5, y0 - 35), fill=color)
        d.text((x0 + j * cw + 20, y0 - 130), sample, fill="#111827", font=font(23, True))
    for i, (label, row) in enumerate(zip(labels, matrix)):
        yy = y0 + i * ch
        d.text((350, yy + 12), label, fill="#111827", font=font(24, True))
        for j, z in enumerate(row):
            xx = x0 + j * cw
            d.rectangle((xx, yy, xx + cw - 5, yy + ch - 4), fill=diverging_color(float(z)))
        if i == 9:
            d.line((330, yy + ch + 14, x0 + 6 * cw, yy + ch + 14), fill="#6B7280", width=3)
            d.text((90, y0 + 4 * ch), "TRA", fill="#374151", font=font(30, True))
            d.text((90, y0 + 14 * ch), "TRB", fill="#374151", font=font(30, True))
    lx, ly = 600, 1510
    for k, z in enumerate(np.linspace(-2, 2, 101)):
        d.rectangle((lx + k * 8, ly, lx + k * 8 + 8, ly + 35), fill=diverging_color(float(z)))
    d.text((lx - 45, ly + 45), "-2", fill="#4B5563", font=font(22))
    d.text((lx + 390, ly + 45), "0", fill="#4B5563", font=font(22))
    d.text((lx + 790, ly + 45), "+2", fill="#4B5563", font=font(22))
    img.save(out, dpi=(300, 300))


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    filtered, qc = load_data()
    clones = aggregate_clones(filtered)
    metrics, rare = make_metrics(clones)
    summary = make_group_summary(metrics, rare)
    usage, vdiff = make_v_usage(clones)
    overlap = make_overlap(clones)
    recurrence = make_clone_recurrence(clones)
    snp_concordance = make_snp_concordance()

    filtered.to_csv(TABLES / "productive_tcr_airr_filtered.tsv", sep="\t", index=False)
    clones.to_csv(TABLES / "productive_tcr_clonotypes.tsv", sep="\t", index=False)
    qc.to_csv(TABLES / "sample_locus_qc.tsv", sep="\t", index=False)
    metrics.to_csv(TABLES / "diversity_metrics.tsv", sep="\t", index=False)
    rare.to_csv(TABLES / "rarefaction_metrics.tsv", sep="\t", index=False)
    summary.to_csv(TABLES / "group_comparison_metrics.tsv", sep="\t", index=False)
    usage.to_csv(TABLES / "v_gene_usage_long.tsv", sep="\t", index=False)
    vdiff.to_csv(TABLES / "v_gene_group_comparison.tsv", sep="\t", index=False)
    overlap.to_csv(TABLES / "trb_pairwise_overlap.tsv", sep="\t", index=False)
    recurrence.to_csv(TABLES / "trb_clonotype_recurrence_frequency_matrix.tsv", sep="\t", index=False)
    if len(snp_concordance):
        snp_concordance.to_csv(TABLES / "rna_snp_pairwise_concordance.tsv", sep="\t", index=False)

    top = clones.groupby(["sample", "locus"], group_keys=False).head(20)
    top.to_csv(TABLES / "top20_clonotypes_per_sample_locus.tsv", sep="\t", index=False)

    draw_group_dot_panels(metrics, rare, summary, FIGURES / "Fig1_TRB_diversity_summary.png")
    draw_rank_abundance(clones, FIGURES / "Fig2_TRB_rank_abundance.png")
    draw_clonal_size(clones, FIGURES / "Fig3_TRB_clonal_size.png")
    draw_v_heatmap(usage, vdiff, FIGURES / "Fig4_TCR_Vgene_usage_heatmap.png")
    draw_overlap_heatmaps(overlap, FIGURES / "Fig5_TRB_overlap_heatmaps.png")

    print(summary[summary["locus"].eq("TRB")].to_string(index=False))


if __name__ == "__main__":
    main()
