#!/usr/bin/env python3

import argparse
import json
import sys
from pathlib import Path
import pandas as pd

def read_top3_mean_score(scorefile):
    with open(scorefile) as fh:
        score_lines = [line.strip() for line in fh if line.startswith("SCORE:")]
    header = score_lines[0].split()
    data_rows = [line.split() for line in score_lines[1:]]
    df = pd.DataFrame(data_rows, columns=header)
    df["total_score"] = pd.to_numeric(df["total_score"])
    if len(df) != 50:
        raise ValueError(f"Unexpected format in the score file {scorefile}")
    return df.nsmallest(3, "total_score")["total_score"].mean()

def read_mean_plddt(rankfile):
    with open(rankfile) as fh:
        rank = json.load(fh)
    return pd.Series(rank["plddts"], dtype=float).mean()

def map_seq_to_file(paths):
    return {Path(path).parent.name: path for path in paths}

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-m", "--map", required=True, help="Variant map CSV")
    parser.add_argument("-r", "--ranks", nargs="+", required=True, help="AF2 ranking_debug.json files")
    parser.add_argument("-s", "--scores", nargs="+", required=True, help="Rosetta score files")
    parser.add_argument("-o", "--out", required=True, help="Output summary table")
    args = parser.parse_args()

    out_table = Path(args.out)
    out_table.parent.mkdir(parents=True, exist_ok=True)

    variant_map = pd.read_csv(args.map, keep_default_na=False)
    rank_files = map_seq_to_file(args.ranks)
    score_files = map_seq_to_file(args.scores)

    # WT calculations:
    wt_rows = variant_map[variant_map["hgvs"] == "WT"]
    wt_row = wt_rows.iloc[0]
    wt_seq_id = wt_row["seq_id"]
    if wt_seq_id not in rank_files:
        raise ValueError(f"No AF2 output file 'ranking_debug.json' found for WT seq_id {wt_seq_id}")
    if wt_seq_id not in score_files:
        raise ValueError(f"No Rosetta score file found for WT seq_id {wt_seq_id}")
    wt_len = int(wt_row["output_length"])
    wt_dg = read_top3_mean_score(score_files[wt_seq_id])
    wt_mean_plddt = read_mean_plddt(rank_files[wt_seq_id])

    # Variant calculations:
    rows = []
    for _, row_in in variant_map[variant_map["hgvs"] != "WT"].iterrows():
        hgvs = row_in["hgvs"]
        seq_id = row_in["seq_id"]
        if seq_id not in rank_files:
            raise ValueError(f"No AF2 rank file found for seq_id {seq_id} ({hgvs})")
        if seq_id not in score_files:
            raise ValueError(f"No Rosetta score file found for seq_id {seq_id} ({hgvs})")
        variant_len = int(row_in["output_length"])
        variant_mean_plddt = read_mean_plddt(rank_files[seq_id])
        variant_dg = read_top3_mean_score(score_files[seq_id])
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
                     "dplddt": variant_mean_plddt - wt_mean_plddt})

    df = pd.DataFrame(rows)
    df = df.sort_values("hgvs").reset_index(drop=True)
    df.to_csv(out_table, index=False)

if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"ERROR: {type(e).__name__}: {e}", file=sys.stderr)
        sys.exit(1)
