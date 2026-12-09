#!/usr/bin/env python3
"""Summarize MntJULiP Month1 vs Month4 results (Python 3.7+, stdlib).

DSA: per-intron adjusted p-value (q_value).
DSR: GROUP-level q_value and INTRON-level delta_psi (Month4 - Month1).
Nominal DSR hits (p_value <= --nominal-p) are exploratory, NOT FDR discoveries.
Never changes MntJULiP source files or previous summary outputs.
"""

import argparse
import csv
import math
import statistics
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

FILES = ("diff_introns.txt", "diff_spliced_groups.txt", "diff_spliced_introns.txt",
         "intron_data.txt", "group_data.txt")
COORDS = ("chrom", "start", "end", "strand")
DSA_COLS = list(COORDS) + ["gene_name", "status", "p_value", "q_value",
                                "avg_read_counts(Month1)", "avg_read_counts(Month4)", "direction"]
DSR_COLS = ["group_id"] + list(COORDS) + ["gene_name", "group_p_value",
            "group_q_value", "psi(Month1)", "psi(Month4)", "delta_psi",
            "direction", "passes_dpsi_cutoff", "FDR_significant_group"]
PSI_COLS = ["group_id"] + list(COORDS) + ["gene_name", "status",
            "group_p_value", "group_q_value", "delta_psi", "passes_dpsi_cutoff",
            "psi_values(Month1)", "psi_values(Month4)", "mean_PSI_Month1",
            "SD_PSI_Month1", "valid_reps_Month1", "mean_PSI_Month4",
            "SD_PSI_Month4", "valid_reps_Month4"]
DSA_QC_COLS = DSA_COLS + ["read_counts(Month1)", "read_counts(Month4)",
            "n_valid_Month1", "n_valid_Month4", "n_nonzero_Month1",
            "n_nonzero_Month4", "mean_raw_Month1", "mean_raw_Month4",
            "total_raw_counts", "total_raw_lt10", "max_group_nonzero_reps_lt2",
            "support_status"]


def default_results():
    paths = Path(__file__).resolve().parent.parent / "configs" / "paths.sh"
    if not paths.is_file():
        raise ValueError("configs/paths.sh not found; supply --results explicitly")
    base = subprocess.check_output(
        ["bash", "-c", 'source "$1"; printf "%s" "$BASEDIR"', "bash", str(paths)],
        universal_newlines=True).strip()
    if not base:
        raise ValueError("BASEDIR is empty")
    return Path(base) / "MntJULiP" / "Ctrl-vs-Test"


def read_tsv(path, required):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(required) - set(reader.fieldnames or [])
        if missing:
            raise ValueError("{} missing columns: {}".format(path, sorted(missing)))
        for row in reader:
            yield row


def num(value):
    try:
        v = float(value)
        return v if math.isfinite(v) else None
    except (ValueError, TypeError):
        return None


def key(row):
    return tuple(row[c] for c in COORDS)


def write_tsv(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def comma_stats(value):
    raw = [v.strip() for v in (value or "").split(",")]
    numbers = [num(v) for v in raw]
    numbers = [v for v in numbers if v is not None]
    if not numbers:
        return "", "", 0, 0, "", 0
    mean = sum(numbers) / len(numbers)
    sd = statistics.stdev(numbers) if len(numbers) > 1 else None
    return ("{:.6g}".format(mean),
            "{:.6g}".format(sd) if sd is not None else "",
            len(numbers), sum(v > 0 for v in numbers),
            "{:.6g}".format(sum(numbers)), sum(numbers))


def direction(first, second, prefix):
    if first is None or second is None:
        return "undetermined"
    if second > first:
        return "higher_{}_Month4".format(prefix) if prefix else "higher_Month4"
    if first > second:
        return "higher_{}_Month1".format(prefix) if prefix else "higher_Month1"
    return "equal"


def safe_pval(v):
    return v if v is not None and 0 <= v <= 1 else None


def main():
    parser = argparse.ArgumentParser(description="MntJULiP summary + exploratory DSR/DSA QC")
    parser.add_argument("--results", type=Path, help="directory with five MntJULiP txt files")
    parser.add_argument("--output", type=Path, help="new summary folder (default: *_summary_v2)")
    parser.add_argument("--fdr", type=float, default=0.05)
    parser.add_argument("--dpsi", type=float, default=0.05)
    parser.add_argument("--nominal-p", type=float, default=0.05)
    args = parser.parse_args()
    for value, name in [(args.fdr, "--fdr"), (args.nominal_p, "--nominal-p"),
                        (args.dpsi, "--dpsi")]:
        if not math.isfinite(value) or not 0 <= value <= 1:
            parser.error("{} must be in [0, 1]".format(name))
    results = (args.results or default_results()).expanduser().resolve()
    output = (args.output or results.parent / (results.name + "_summary_v2")).expanduser().resolve()
    if output == results or results in output.parents or output in results.parents:
        parser.error("output must be separate from input folder and its parents")
    if output.exists():
        parser.error("output folder already exists (not overwriting): {}".format(output))
    for name in FILES:
        if not (results / name).is_file():
            parser.error("missing input: {}".format(results / name))

    # DSA significance is evaluated at the intron level.
    dsa_rows = []
    dsa_counts = Counter()
    dsa_genes = defaultdict(set)
    for row in read_tsv(results / "diff_introns.txt", DSA_COLS[:-1]):
        dsa_counts["all"] += 1
        q = safe_pval(num(row["q_value"]))
        if q is None:
            continue
        dsa_counts["tested"] += 1
        if q > args.fdr:
            continue
        a, b = num(row["avg_read_counts(Month1)"]), num(row["avg_read_counts(Month4)"])
        item = {c: row[c] for c in DSA_COLS if c != "direction"}
        item["direction"] = direction(a, b, "")
        dsa_rows.append(item)
        dsa_counts[item["direction"]] += 1
        if row["gene_name"].strip() not in ("", ".", "NA", "None"):
            dsa_genes[row["gene_name"]].add(key(row))
    dsa_rows.sort(key=lambda r: (num(r["q_value"]), r["chrom"], int(r["start"])))

    # The DSR test's p/q-values belong to groups (bunches), not to individual introns.
    groups, stats = {}, Counter()
    p_values, q_values = [], []
    for row in read_tsv(results / "diff_spliced_groups.txt",
                        ("group_id", "p_value", "q_value")):
        gid = row["group_id"]
        if gid in groups:
            raise ValueError("duplicate group ID: " + gid)
        groups[gid] = row
        stats["groups"] += 1
        p, q = safe_pval(num(row["p_value"])), safe_pval(num(row["q_value"]))
        if p is not None:
            p_values.append(p)
        if q is not None:
            q_values.append(q)
    nominal_ids = {g for g, r in groups.items()
                   if (safe_pval(num(r["p_value"])) is not None and
                       num(r["p_value"]) <= args.nominal_p)}
    sig_ids = {g for g, r in groups.items()
               if (safe_pval(num(r["q_value"])) is not None and
                   num(r["q_value"]) <= args.fdr)}

    dsr_significant, dsr_exploratory = [], []
    seen_sig, seen_exp = set(), set()
    dsr_gene_introns, dsr_gene_groups = defaultdict(set), defaultdict(set)
    dsr_group_effect = set()
    dsr_count = Counter()
    group_intron_count, group_effect_count = Counter(), Counter()
    for row in read_tsv(results / "diff_spliced_introns.txt",
                        ["group_id"] + list(COORDS) + ["gene_name", "psi(Month1)",
                         "psi(Month4)", "delta_psi"]):
        dsr_count["all"] += 1
        gid = row["group_id"]
        if gid not in groups:
            raise ValueError("DSR intron references absent group: " + gid)
        delta = num(row["delta_psi"])
        if delta is not None:
            dsr_count["numeric_delta"] += 1
        group_intron_count[gid] += 1
        passed = delta is not None and abs(delta) >= args.dpsi
        if passed:
            group_effect_count[gid] += 1
        if gid not in nominal_ids and gid not in sig_ids:
            continue
        intron_pair = (gid,) + key(row)
        group = groups[gid]
        item = {c: row[c] for c in ["group_id"] + list(COORDS) +
                ["gene_name", "psi(Month1)", "psi(Month4)", "delta_psi"]}
        item.update(group_p_value=group["p_value"], group_q_value=group["q_value"],
                    direction=("higher_PSI_Month4" if delta is not None and delta > 0
                               else "higher_PSI_Month1" if delta is not None and delta < 0
                               else "equal" if delta == 0 else "undetermined"),
                    passes_dpsi_cutoff="yes" if passed else "no",
                    FDR_significant_group="yes" if gid in sig_ids else "no")
        # Exploratory results retain ALL introns from nominal groups, with dPSI flag.
        if gid in nominal_ids and intron_pair not in seen_exp:
            seen_exp.add(intron_pair)
            dsr_exploratory.append(item)
        # FDR-significant groups additionally require an intron-specific |dPSI| cutoff.
        if gid in sig_ids and passed and intron_pair not in seen_sig:
            seen_sig.add(intron_pair)
            dsr_significant.append(item)
            dsr_group_effect.add(gid)
            if row["gene_name"].strip() not in ("", ".", "NA", "None"):
                dsr_gene_introns[row["gene_name"]].add(key(row))
                dsr_gene_groups[row["gene_name"]].add(gid)
    dsr_significant.sort(key=lambda r: (num(r["group_q_value"]),
                                        -abs(num(r["delta_psi"])), r["group_id"]))
    dsr_exploratory.sort(key=lambda r: (num(r["group_p_value"]),
                                          -(abs(num(r["delta_psi"])) if num(r["delta_psi"]) is not None else -1),
                                          r["group_id"]))

    group_fields = list(next(iter(groups.values())).keys()) if groups else ["group_id", "p_value", "q_value"]
    def group_output(ids):
        output_rows = []
        for gid in sorted(ids, key=lambda g: (num(groups[g]["p_value"]) or 0, g)):
            item = dict(groups[gid])
            item["intron_rows"] = group_intron_count[gid]
            item["introns_passing_dpsi"] = group_effect_count[gid]
            item["has_intron_with_required_dpsi"] = "yes" if group_effect_count[gid] else "no"
            item["FDR_significant_group"] = "yes" if gid in sig_ids else "no"
            output_rows.append(item)
        return output_rows

    # Replicate PSI data, for significant and exploratory pairs.
    significant_map = {(r["group_id"],) + key(r): r for r in dsr_significant}
    exploratory_map = {(r["group_id"],) + key(r): r for r in dsr_exploratory}
    signif_psi, explor_psi = [], []
    group_status = Counter()
    for row in read_tsv(results / "group_data.txt",
                        ["group_id"] + list(COORDS) + ["status", "psi_values(Month1)",
                         "psi_values(Month4)"]):
        stats["group_data_rows"] += 1
        group_status[row["status"]] += 1
        pair = (row["group_id"],) + key(row)
        matched = significant_map.get(pair) or exploratory_map.get(pair)
        if matched is None:
            continue
        a, sda, na, _, _, _ = comma_stats(row["psi_values(Month1)"])
        b, sdb, nb, _, _, _ = comma_stats(row["psi_values(Month4)"])
        item = {c: row.get(c, "") for c in ["group_id"] + list(COORDS) +
                ["gene_name", "status", "psi_values(Month1)", "psi_values(Month4)"]}
        item.update(group_p_value=matched["group_p_value"],
                    group_q_value=matched["group_q_value"],
                    delta_psi=matched["delta_psi"],
                    passes_dpsi_cutoff=matched["passes_dpsi_cutoff"],
                    mean_PSI_Month1=a, SD_PSI_Month1=sda, valid_reps_Month1=na,
                    mean_PSI_Month4=b, SD_PSI_Month4=sdb, valid_reps_Month4=nb)
        if pair in significant_map:
            signif_psi.append(item)
        if pair in exploratory_map:
            explor_psi.append(item)

    # Read raw counts for significant DSA introns, without importing all 330k introns.
    dsa_by_coord = {key(r): r for r in dsa_rows}
    dsa_qc, intron_status = [], Counter()
    for row in read_tsv(results / "intron_data.txt", list(COORDS) +
                        ["status", "read_counts(Month1)", "read_counts(Month4)"]):
        stats["intron_data_rows"] += 1
        intron_status[row["status"]] += 1
        base = dsa_by_coord.get(key(row))
        if base is None:
            continue
        a, _, na, nza, _, suma = comma_stats(row["read_counts(Month1)"])
        b, _, nb, nzb, _, sumb = comma_stats(row["read_counts(Month4)"])
        has_counts = na > 0 and nb > 0
        item = dict(base)
        item.update({"read_counts(Month1)": row["read_counts(Month1)"],
                     "read_counts(Month4)": row["read_counts(Month4)"],
                     "n_valid_Month1": na, "n_valid_Month4": nb,
                     "n_nonzero_Month1": nza, "n_nonzero_Month4": nzb,
                     "mean_raw_Month1": a, "mean_raw_Month4": b,
                     "total_raw_counts": "{:.6g}".format(suma + sumb) if has_counts else "",
                     "total_raw_lt10": ("yes" if suma + sumb < 10 else "no") if has_counts else "NA",
                     "max_group_nonzero_reps_lt2": ("yes" if max(nza, nzb) < 2 else "no") if has_counts else "NA",
                     "support_status": row["status"]})
        dsa_qc.append(item)
    dsa_qc.sort(key=lambda r: (num(r["q_value"]), r["chrom"], int(r["start"])))

    genes = []
    for name in set(dsa_genes) | set(dsr_gene_introns):
        genes.append({"gene_name": name,
                      "DSA_unique_introns": len(dsa_genes.get(name, ())),
                      "DSR_unique_introns": len(dsr_gene_introns.get(name, ())),
                      "DSR_unique_groups": len(dsr_gene_groups.get(name, ())),
                      "both_DSA_and_DSR": "yes" if name in dsa_genes and name in dsr_gene_introns else "no"})
    genes.sort(key=lambda r: (-r["DSA_unique_introns"]-r["DSR_unique_introns"], r["gene_name"]))

    # We never overwrite earlier summaries. Save only after successful parsing.
    output.mkdir(parents=True, exist_ok=False)
    write_tsv(output / "significant_DSA_introns.tsv", DSA_COLS, dsa_rows)
    write_tsv(output / "significant_DSR_groups.tsv",
              group_fields + ["intron_rows", "introns_passing_dpsi",
                              "has_intron_with_required_dpsi", "FDR_significant_group"], group_output(sig_ids))
    write_tsv(output / "significant_DSR_intron_group_pairs.tsv", DSR_COLS, dsr_significant)
    write_tsv(output / "significant_DSR_replicate_PSI.tsv", PSI_COLS, signif_psi)
    write_tsv(output / "gene_summary.tsv", ["gene_name", "DSA_unique_introns",
              "DSR_unique_introns", "DSR_unique_groups", "both_DSA_and_DSR"], genes)
    write_tsv(output / "exploratory_DSR_groups.tsv",
              group_fields + ["intron_rows", "introns_passing_dpsi",
                              "has_intron_with_required_dpsi", "FDR_significant_group"], group_output(nominal_ids))
    write_tsv(output / "exploratory_DSR_introns.tsv", DSR_COLS, dsr_exploratory)
    write_tsv(output / "exploratory_DSR_replicate_PSI.tsv", PSI_COLS, explor_psi)
    write_tsv(output / "DSA_count_quality.tsv", DSA_QC_COLS, dsa_qc)

    metrics = [
        ("DSA_total_rows", dsa_counts["all"]),
        ("DSA_with_numeric_q_value", dsa_counts["tested"]),
        ("DSA_significant_introns", len(dsa_rows)),
        ("DSA_higher_Month1", dsa_counts["higher_Month1"]),
        ("DSA_higher_Month4", dsa_counts["higher_Month4"]),
        ("DSA_with_raw_count_matches", len(dsa_qc)),
        ("DSA_raw_total_lt10", sum(r["total_raw_lt10"] == "yes" for r in dsa_qc)),
        ("DSA_max_group_nonzero_reps_lt2", sum(r["max_group_nonzero_reps_lt2"] == "yes" for r in dsa_qc)),
        ("DSR_total_groups", stats["groups"]),
        ("DSR_groups_with_numeric_p_value", len(p_values)),
        ("DSR_groups_with_numeric_q_value", len(q_values)),
        ("DSR_min_p_value", min(p_values) if p_values else "NA"),
        ("DSR_min_q_value", min(q_values) if q_values else "NA"),
        ("DSR_nominal_p_at_threshold", len(nominal_ids)),
        ("DSR_nominal_p_le_0.05", sum(p <= 0.05 for p in p_values)),
        ("DSR_FDR_q_le_0.05", sum(q <= 0.05 for q in q_values)),
        ("DSR_FDR_q_le_0.10", sum(q <= 0.10 for q in q_values)),
        ("DSR_significant_groups_FDR_only", len(sig_ids)),
        ("DSR_significant_groups_with_dPSI_effect", len(dsr_group_effect)),
        ("DSR_intron_group_rows", dsr_count["all"]),
        ("DSR_rows_with_numeric_delta_PSI", dsr_count["numeric_delta"]),
        ("DSR_significant_intron_group_pairs", len(dsr_significant)),
        ("DSR_significant_unique_introns", len({key(r) for r in dsr_significant})),
        ("DSR_exploratory_intron_group_pairs", len(dsr_exploratory)),
        ("DSR_exploratory_pairs_passing_dPSI", sum(r["passes_dpsi_cutoff"] == "yes" for r in dsr_exploratory)),
        ("DSR_replicate_PSI_rows_matched", len(signif_psi)),
        ("DSR_exploratory_replicate_PSI_rows_matched", len(explor_psi)),
        ("intron_data_rows", stats["intron_data_rows"]),
        ("group_data_rows", stats["group_data_rows"]),
        ("gene_labels_DSA", len(dsa_genes)),
        ("gene_labels_DSR", len(dsr_gene_introns)),
        ("gene_labels_DSA_and_DSR", len(set(dsa_genes) & set(dsr_gene_introns))),
    ]
    metrics.extend(("intron_data_status_"+k, v) for k,v in sorted(intron_status.items()))
    metrics.extend(("group_data_status_"+k, v) for k,v in sorted(group_status.items()))
    write_tsv(output / "summary_metrics.tsv", ["metric", "value"],
              ({"metric": k, "value": v} for k, v in metrics))
    write_tsv(output / "DSR_statistical_diagnostics.tsv", ["metric", "value"],
              ({"metric": k, "value": v} for k, v in metrics if k.startswith("DSR_")))

    intervals = [(0.0, 0.001), (0.001, 0.01), (0.01, 0.05), (0.05, 0.1),
                 (0.1, 0.5), (0.5, 1.0)]
    hist_rows = []
    for low, high in intervals:
        hist_rows.append({"interval": "[{:.3g},{:.3g}{}".format(low, high, "]" if high == 1 else ")"),
                          "p_value_count": sum(low <= v <= high if high == 1 else low <= v < high for v in p_values),
                          "q_value_count": sum(low <= v <= high if high == 1 else low <= v < high for v in q_values)})
    write_tsv(output / "DSR_pvalue_distribution.tsv", ["interval", "p_value_count", "q_value_count"], hist_rows)

    report = [
        "MntJULiP | Month1 vs Month4 | DSA + DSR (summary v2)",
        "Inputs: {}".format(results),
        "Criteria: q <= {}; DSR |delta_psi| >= {}; exploratory p <= {}".format(args.fdr, args.dpsi, args.nominal_p),
        "",
        "DSA (Differential Splicing Abundance):",
        "  Intron rows: {} | q-values: {} | significant: {}".format(dsa_counts["all"], dsa_counts["tested"], len(dsa_rows)),
        "  Higher abundance in Month1: {} | Month4: {}".format(dsa_counts["higher_Month1"], dsa_counts["higher_Month4"]),
        "  Raw-count matches: {} of {}".format(len(dsa_qc), len(dsa_rows)),
        "  Total raw count < 10 (exploratory QC): {}".format(sum(r["total_raw_lt10"] == "yes" for r in dsa_qc)),
        "",
        "DSR (Differential Splicing Ratio):",
        "  Groups: {} | numeric p-values: {} | numeric q-values: {}".format(stats["groups"], len(p_values), len(q_values)),
        "  Minimum p-value: {} | minimum q-value: {}".format(min(p_values) if p_values else "NA", min(q_values) if q_values else "NA"),
        "  Nominal p <= {}: {} groups (EXPLORATORY, not FDR-significant)".format(args.nominal_p, len(nominal_ids)),
        "  q <= {}: {} groups; with >=1 intron passing |dPSI|: {}".format(args.fdr, len(sig_ids), len(dsr_group_effect)),
        "  Exploratory intron-group pairs: {} ({} passing dPSI cutoff)".format(
            len(dsr_exploratory), sum(r["passes_dpsi_cutoff"] == "yes" for r in dsr_exploratory)),
        "  Exploratory per-replicate PSI rows: {}".format(len(explor_psi)),
        "",
        "Supporting data: intron_data={} rows; group_data={} rows".format(
            stats["intron_data_rows"], stats["group_data_rows"]),
        "Gene labels: DSA={} ; DSR={} ; intersection={}".format(
            len(dsa_genes), len(dsr_gene_introns), len(set(dsa_genes) & set(dsr_gene_introns))),
        "",
        "Interpretation notes:",
        "- DSR q-value tests groups (bunches); dPSI is assigned to introns within groups.",
        "- DSR delta_psi = PSI(Month4) - PSI(Month1); positive means higher relative usage in Month4.",
        "- Nominal p-values are exploratory and do not establish FDR significance.",
        "- Same intron can appear in multiple groups; distinct genomic coordinates should be counted separately.",
        "- DSA direction uses estimated mean counts, NOT an independent fold-change hypothesis test.",
        "- Raw-count QC flags are exploratory diagnostics, not additional statistical significance tests.",
        "- Age and sex are imbalanced; results cannot be interpreted as age-specific effects alone.",
        "- Exported p=0 may reflect numerical precision/underflow; it is not proof of zero probability.",
        "- Significant results do not prove biological function.",
    ]
    (output / "summary_report.txt").write_text("\n".join(report) + "\n", encoding="utf-8")
    print("\n".join(report))
    print("\nSaved 13 files to: {}".format(output))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as err:
        print("ERROR: {}".format(err), file=sys.stderr)
        sys.exit(1)
