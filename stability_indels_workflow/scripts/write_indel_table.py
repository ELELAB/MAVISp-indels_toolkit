#!/usr/bin/env python3

import argparse
import math
from pathlib import Path
import pandas as pd

def read_scores(scorefile):
    with open(scorefile) as fh:
        score_lines = [line.strip() for line in fh if line.startswith("SCORE:")]

    header = score_lines[0].split()
    data_rows = [line.split() for line in score_lines[1:]]
    df = pd.DataFrame(data_rows, columns=header)
    df["total_score"] = pd.to_numeric(df["total_score"])

    if len(df) != 50:
        raise ValueError(f"Expected 50 Rosetta structures in {scorefile}, found {len(df)}")

    if (not df["total_score"].map(math.isfinite).all()
            or df["description"].duplicated().any()):
        raise ValueError(f"Invalid scores or duplicate structure tags in {scorefile}")

    return df

def read_top3_mean_score(scorefile):
    return read_scores(scorefile).nsmallest(3, "total_score")["total_score"].mean()

def read_mean_plddt(metrics_file):
    df = pd.read_csv(metrics_file)
    if "mean_plddt" not in df.columns:
        raise ValueError(f"Missing 'mean_plddt' column in {metrics_file}")
    if len(df) != 5:
        raise ValueError(f"Expected 5 AlphaFold models in {metrics_file}, found {len(df)}")
    return df["mean_plddt"].mean()

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-m", "--map", required=True, help="Variant map CSV")
    parser.add_argument("-a", "--af-metrics", nargs="+", required=True, help="AlphaFold trimmed-model metrics CSV files")
    parser.add_argument("-s", "--scores", nargs="+", required=True, help="Rosetta score files")
    parser.add_argument("--qc", nargs="+", required=True, help="Pre- and post-Relax PROCHECK flags")
    parser.add_argument("-o", "--out", required=True, help="Output summary table")
    args = parser.parse_args()

    out_table = Path(args.out)
    out_table.parent.mkdir(parents=True, exist_ok=True)

    variant_map = pd.read_csv(args.map, keep_default_na=False)
    af_metric_files = {Path(path).parent.name: path for path in args.af_metrics}
    score_files = {Path(path).parent.name: path for path in args.scores}
    qc_flags = {str(Path(path).resolve()): Path(path).read_text().strip() for path in args.qc}
    if any(label not in {"Green", "Yellow", "Red"} for label in qc_flags.values()):
        raise ValueError("Invalid PROCHECK classification")

    def get_qc(rep, stage):
        directory, prefix, ranks = (("procheck", "ranked", range(5)) if stage == "pre"
                                    else ("procheck_relaxed", "best", range(1, 4)))
        labels = {}
        for rank in ranks:
            model = f"{prefix}_{rank}"
            path = str((Path("output_folder") / directory / rep / model / f"{model}_procheck.done").resolve())
            labels[model] = qc_flags[path]
        return max(labels.values(), key={"Green": 0, "Yellow": 1, "Red": 2}.get)

    qc = {rep: {stage: get_qc(rep, stage) for stage in ("pre", "post")}
          for rep in variant_map["representative_id"].unique()}

    # WT calculations
    wt_rows = variant_map[variant_map["hgvs"] == "WT"]

    if len(wt_rows) != 1:
        raise ValueError(f"Expected exactly one WT row in {args.map}, found {len(wt_rows)}")

    wt_row = wt_rows.iloc[0]
    wt_id = wt_row["representative_id"]

    if wt_id not in af_metric_files:
        raise ValueError(f"No AlphaFold metrics file found for WT representative {wt_id}")
    if wt_id not in score_files:
        raise ValueError(f"No Rosetta score file found for WT representative {wt_id}")

    wt_len = int(wt_row["trimmed_wt_length"])
    wt_dg = read_top3_mean_score(score_files[wt_id])
    wt_mean_plddt = read_mean_plddt(af_metric_files[wt_id])

    # Variant calculations
    rows = []

    for _, row_in in variant_map[variant_map["hgvs"] != "WT"].iterrows():
        hgvs = row_in["hgvs"]
        representative_id = row_in["representative_id"]

        if representative_id not in af_metric_files:
            raise ValueError(f"No AlphaFold metrics file found for representative {representative_id} ({hgvs})")
        if representative_id not in score_files:
            raise ValueError(f"No Rosetta score file found for representative {representative_id} ({hgvs})")

        variant_len = int(row_in["trimmed_variant_length"])
        variant_mean_plddt = read_mean_plddt(af_metric_files[representative_id])
        variant_dg = read_top3_mean_score(score_files[representative_id])

        rows.append({"hgvs": hgvs,
                     "type": row_in["type"],
                     "wt_length": wt_len,
                     "variant_length": variant_len,
                     "wt_dg": wt_dg,
                     "variant_dg": variant_dg,
                     "variant_dg_norm": wt_len * (variant_dg / variant_len),
                     "ddg": wt_len * (variant_dg / variant_len) - wt_dg,
                     "wt_mean_plddt": wt_mean_plddt,
                     "variant_mean_plddt": variant_mean_plddt,
                     "dplddt": variant_mean_plddt - wt_mean_plddt,
                     "procheck_pre": qc[representative_id]["pre"],
                     "procheck_post": qc[representative_id]["post"]})

    df = pd.DataFrame(rows)
    df = df.sort_values("hgvs").reset_index(drop=True)
    df.to_csv(out_table, index=False, na_rep="NA")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
            raise SystemExit(f"ERROR: {type(e).__name__}: {e}")
