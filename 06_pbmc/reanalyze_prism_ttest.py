"""Compute unpaired t tests and prepare tables for the repertoire panels."""

from __future__ import annotations

import math
import os
from pathlib import Path

import numpy as np
import pandas as pd

from analyze_trust4 import _regularized_beta, ordinary_unpaired_t_test


# Keep all study data and generated files outside the source directories.
WORK = Path(os.environ.get("CIITA_WORK") or Path(__file__).resolve().parents[1] / "work")
BASE = WORK.expanduser().resolve() / "06_pbmc"
SOURCE = BASE / "tables"
OUT = BASE / "Prism_unpaired_ttest"
TABLES = OUT / "tables"
FIGURES = OUT / "figures"
SAMPLES = ["NC1", "NC2", "NC3", "CIITA_OE1", "CIITA_OE2", "CIITA_OE3"]
LOCI = ["TRA", "TRB", "TRG", "TRD"]


def prism_stats(nc: pd.Series, oe: pd.Series) -> dict[str, float | int | str]:
    """Match Prism ordinary unpaired, two-tailed Student t test output."""
    x = np.asarray(nc, dtype=float)
    y = np.asarray(oe, dtype=float)
    if len(x) != 3 or len(y) != 3:
        raise ValueError("Expected three NC and three CIITA-OE biological samples")
    v_nc = float(x.var(ddof=1))
    v_oe = float(y.var(ddof=1))
    df = len(x) + len(y) - 2
    pooled_var = ((len(x) - 1) * v_nc + (len(y) - 1) * v_oe) / df
    pooled_sd = math.sqrt(pooled_var)
    difference = float(y.mean() - x.mean())
    sem_difference = math.sqrt(pooled_var * (1.0 / len(x) + 1.0 / len(y)))
    if pooled_var == 0:
        if difference == 0:
            t_stat, p = 0.0, 1.0
        else:
            t_stat, p = math.copysign(math.inf, difference), 0.0
    else:
        t_stat, _, p = ordinary_unpaired_t_test(pd.Series(y), pd.Series(x))
    # n=3 vs n=3 throughout this experiment, hence df=4.
    t_critical_975 = 2.7764451051977987
    ci_low = difference - t_critical_975 * sem_difference
    ci_high = difference + t_critical_975 * sem_difference
    cohen_d = difference / pooled_sd if pooled_sd else (0.0 if difference == 0 else math.copysign(math.inf, difference))
    hedges_correction = 1.0 - 3.0 / (4.0 * df - 1.0)
    hedges_g = cohen_d * hedges_correction
    eta_squared = 1.0 if math.isinf(t_stat) else t_stat * t_stat / (t_stat * t_stat + df)

    if v_nc == 0 and v_oe == 0:
        f_ratio = 1.0
        f_p = 1.0
        f_num_group = "equal_zero_variance"
    else:
        if v_oe >= v_nc:
            f_ratio, dfn, dfd, f_num_group = v_oe / v_nc if v_nc else math.inf, 2, 2, "CIITA-OE"
        else:
            f_ratio, dfn, dfd, f_num_group = v_nc / v_oe if v_oe else math.inf, 2, 2, "NC"
        if math.isfinite(f_ratio):
            z = (dfn * f_ratio) / (dfn * f_ratio + dfd)
            upper_tail = 1.0 - _regularized_beta(dfn / 2.0, dfd / 2.0, z)
            f_p = min(1.0, 2.0 * upper_tail)
        else:
            f_p = 0.0

    return {
        "n_NC": len(x),
        "n_CIITA_OE": len(y),
        "NC_mean": float(x.mean()),
        "NC_sd": math.sqrt(v_nc),
        "CIITA_OE_mean": float(y.mean()),
        "CIITA_OE_sd": math.sqrt(v_oe),
        "difference_OE_minus_NC": difference,
        "SEM_difference": sem_difference,
        "CI95_low": ci_low,
        "CI95_high": ci_high,
        "t_statistic_OE_minus_NC": t_stat,
        "df": df,
        "p_two_sided": p,
        "p_label": "<0.0001" if p < 0.0001 else f"{p:.4f}",
        "eta_squared": eta_squared,
        "cohen_d": cohen_d,
        "hedges_g": hedges_g,
        "F_variance_ratio": f_ratio,
        "F_numerator_group": f_num_group,
        "F_dfn": 2,
        "F_dfd": 2,
        "F_test_p_two_sided": f_p,
        "direction": "higher_in_CIITA-OE" if difference > 0 else "lower_in_CIITA-OE" if difference < 0 else "no_change",
        "significant_p_lt_0.05": bool(p < 0.05),
    }


def grouped_tests(data: pd.DataFrame, value_columns: list[str], analysis: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    results = []
    long_values = []
    for locus in LOCI:
        sub = data[data["locus"].eq(locus)]
        for metric in value_columns:
            nc = sub.loc[sub["group"].eq("NC"), metric]
            oe = sub.loc[sub["group"].eq("CIITA-OE"), metric]
            if len(nc) != 3 or len(oe) != 3 or nc.isna().any() or oe.isna().any():
                continue
            row = {"analysis": analysis, "locus": locus, "metric": metric}
            row.update(prism_stats(nc, oe))
            results.append(row)
            for _, sample_row in sub[["sample", "group", metric]].iterrows():
                long_values.append({
                    "analysis": analysis,
                    "locus": locus,
                    "metric": metric,
                    "sample": sample_row["sample"],
                    "group": sample_row["group"],
                    "value": sample_row[metric],
                })
    return pd.DataFrame(results), pd.DataFrame(long_values)


def bh_adjust(p_values: pd.Series) -> np.ndarray:
    p = np.asarray(p_values, dtype=float)
    order = np.argsort(p)
    ranked = p[order]
    adjusted = ranked * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    out = np.empty_like(adjusted)
    out[order] = np.clip(adjusted, 0.0, 1.0)
    return out


def v_gene_tests(usage: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for locus in LOCI:
        sub = usage[usage["locus"].eq(locus)]
        genes = sub["v_gene"].dropna().astype(str)
        genes = sorted(g for g in genes.unique() if g and g.lower() != "nan")
        for gene in genes:
            pivot = sub[sub["v_gene"].eq(gene)].set_index("sample")["frequency"]
            nc = pd.Series([pivot.get(s, 0.0) for s in ["NC1", "NC2", "NC3"]])
            oe = pd.Series([pivot.get(s, 0.0) for s in ["CIITA_OE1", "CIITA_OE2", "CIITA_OE3"]])
            row = {"analysis": "V_gene_usage", "locus": locus, "v_gene": gene}
            row.update(prism_stats(nc, oe))
            row["mean_frequency_all_samples"] = float(pd.concat([nc, oe]).mean())
            row["prevalence_NC"] = int((nc > 0).sum())
            row["prevalence_CIITA_OE"] = int((oe > 0).sum())
            rows.append(row)
    result = pd.DataFrame(rows)
    result["BH_FDR_within_locus"] = result.groupby("locus")["p_two_sided"].transform(bh_adjust)
    result["significant_FDR_lt_0.05"] = result["BH_FDR_within_locus"] < 0.05
    return result.sort_values(["locus", "p_two_sided", "v_gene"])


def clonal_size_values(clones: pd.DataFrame) -> pd.DataFrame:
    categories = [
        ("Hyperexpanded_ge_5pct", 0.05, math.inf),
        ("Large_1_to_5pct", 0.01, 0.05),
        ("Medium_0.1_to_1pct", 0.001, 0.01),
        ("Rare_lt_0.1pct", 0.0, 0.001),
    ]
    rows = []
    for sample in SAMPLES:
        group = "CIITA-OE" if sample.startswith("CIITA_OE") else "NC"
        for locus in LOCI:
            sub = clones[(clones["sample"].eq(sample)) & (clones["locus"].eq(locus))]
            for category, low, high in categories:
                mask = sub["frequency"].ge(low) & sub["frequency"].lt(high)
                rows.append({
                    "sample": sample,
                    "group": group,
                    "locus": locus,
                    "category": category,
                    "read_fraction": float(sub.loc[mask, "frequency"].sum()),
                    "clonotype_count": int(mask.sum()),
                })
    return pd.DataFrame(rows)


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)

    diversity = pd.read_csv(SOURCE / "diversity_metrics.tsv", sep="\t")
    rare = pd.read_csv(SOURCE / "rarefaction_metrics.tsv", sep="\t")
    qc = pd.read_csv(SOURCE / "sample_locus_qc.tsv", sep="\t")
    usage = pd.read_csv(SOURCE / "v_gene_usage_long.tsv", sep="\t")
    clones = pd.read_csv(SOURCE / "productive_tcr_clonotypes.tsv", sep="\t", low_memory=False)

    combined = diversity.merge(rare, on=["sample", "group", "locus"], how="left")
    diversity_metrics = [
        "read_count", "richness", "shannon", "pielou_evenness", "clonality_1_minus_pielou",
        "simpson_diversity", "inverse_simpson", "gini", "top1_fraction", "top10_fraction",
        "d50_clone_count", "d50_fraction_of_clones", "rarefied_richness_mean", "rarefied_shannon_mean",
    ]
    diversity_tests, diversity_values = grouped_tests(combined, diversity_metrics, "diversity")

    qc_metrics = [
        "all_assemblies", "productive_clear_cdr3_assemblies", "productive_clear_cdr3_reads",
        "productive_cdr3_support_per_million_raw_reads", "complete_vdj_productive_assemblies",
    ]
    qc_tests, qc_values = grouped_tests(qc, qc_metrics, "reconstruction_QC")

    size_values = clonal_size_values(clones)
    size_wide = size_values.rename(columns={"category": "metric", "read_fraction": "value"})
    size_tests = []
    for locus in LOCI:
        for category in size_values["category"].unique():
            sub = size_values[(size_values["locus"].eq(locus)) & (size_values["category"].eq(category))]
            row = {"analysis": "clonal_size_read_fraction", "locus": locus, "metric": category}
            row.update(prism_stats(sub.loc[sub["group"].eq("NC"), "read_fraction"], sub.loc[sub["group"].eq("CIITA-OE"), "read_fraction"]))
            size_tests.append(row)
    size_tests = pd.DataFrame(size_tests)

    v_tests = v_gene_tests(usage)
    all_tests = pd.concat([diversity_tests, qc_tests, size_tests], ignore_index=True)
    all_values = pd.concat([
        diversity_values,
        qc_values,
        size_wide[["locus", "metric", "sample", "group", "value"]].assign(analysis="clonal_size_read_fraction"),
    ], ignore_index=True)

    all_tests.to_csv(TABLES / "all_locus_Prism_unpaired_ttest.tsv", sep="\t", index=False)
    all_values.to_csv(TABLES / "sample_values_long.tsv", sep="\t", index=False)
    v_tests.to_csv(TABLES / "V_gene_usage_Prism_unpaired_ttest.tsv", sep="\t", index=False)
    size_values.to_csv(TABLES / "clonal_size_sample_values.tsv", sep="\t", index=False)

    manifest = pd.DataFrame([
        {"item": "test", "value": "Ordinary unpaired two-tailed Student t test with pooled variance"},
        {"item": "groups", "value": "NC versus CIITA-OE"},
        {"item": "biological_replicates", "value": "3 per group"},
        {"item": "difference", "value": "CIITA-OE minus NC"},
        {"item": "multiple_testing_V_genes", "value": "Raw P plus Benjamini-Hochberg FDR within each locus"},
        {"item": "overlap", "value": "Descriptive only because pairwise comparisons are not independent"},
    ])
    manifest.to_csv(TABLES / "analysis_manifest.tsv", sep="\t", index=False)

    print(all_tests.to_string(index=False))


if __name__ == "__main__":
    main()
