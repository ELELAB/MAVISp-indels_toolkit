#!/usr/bin/env python3

import argparse
import re
from pathlib import Path
import sys
import hashlib
import pandas as pd
from Bio.PDB.Polypeptide import three_to_index, index_to_one

AA3_RE = r"(Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val)"

def aa3_to_1(aa3):
    try:
        return index_to_one(three_to_index(aa3.upper()))
    except KeyError:
        raise ValueError(f"Unsupported amino-acid code '{aa3}'")
    
def make_parsed(mut_type, start=None, end=None, inserted="", deleted_len=0, inserted_len=0,
                ref_aa3_start=None, ref_aa3_end=None):
    return {"type": mut_type,
            "start": start,
            "end": end,
            "inserted": inserted,
            "deleted_len": deleted_len,
            "inserted_len": inserted_len,
            "ref_aa3_start": ref_aa3_start,
            "ref_aa3_end": ref_aa3_end}

def variant_parse(hgvs):

    def parse_inserted(ins_aa3):
        tokens = re.findall(AA3_RE, ins_aa3)
        rebuilt = "".join(tokens)
        if rebuilt != ins_aa3:
            raise ValueError(f"{hgvs}: invalid inserted amino-acid string '{ins_aa3}'")
        inserted = "".join(aa3_to_1(t) for t in tokens)
        if not (1 <= len(inserted) <= 3):
            raise ValueError(f"{hgvs}: only inserted sequences of 1-3 aa are supported")
        return inserted

    if hgvs == "WT":
        return make_parsed("wt")

    m = re.fullmatch(rf"p\.{AA3_RE}(\d+)del", hgvs)
    if m:
        aa3, pos = m.group(1), int(m.group(2))
        if pos < 1:
            raise ValueError(f"{hgvs}: position must be >= 1")
        return make_parsed("del", pos, pos, deleted_len=1,
                           ref_aa3_start=aa3, ref_aa3_end=aa3)

    m = re.fullmatch(rf"p\.{AA3_RE}(\d+)_{AA3_RE}(\d+)del", hgvs)
    if m:
        aa3_start, start, aa3_end, end = m.group(1), int(m.group(2)), m.group(3), int(m.group(4))
        if start < 1 or end < start:
            raise ValueError(f"{hgvs}: invalid deletion interval {start}-{end}")
        deleted_len = end - start + 1
        if not (1 <= deleted_len <= 3):
            raise ValueError(f"{hgvs}: only deletions of 1-3 aa are supported")
        return make_parsed("del", start, end, deleted_len=deleted_len,
                           ref_aa3_start=aa3_start, ref_aa3_end=aa3_end)

    m = re.fullmatch(rf"p\.{AA3_RE}(\d+)dup", hgvs)
    if m:
        aa3, pos = m.group(1), int(m.group(2))
        if pos < 1:
            raise ValueError(f"{hgvs}: position must be >= 1")
        return make_parsed("dup", pos, pos, inserted_len=1,
                           ref_aa3_start=aa3, ref_aa3_end=aa3)

    m = re.fullmatch(rf"p\.{AA3_RE}(\d+)_{AA3_RE}(\d+)dup", hgvs)
    if m:
        aa3_start, start, aa3_end, end = m.group(1), int(m.group(2)), m.group(3), int(m.group(4))
        if start < 1 or end < start:
            raise ValueError(f"{hgvs}: invalid duplication interval {start}-{end}")
        dup_len = end - start + 1
        if not (1 <= dup_len <= 3):
            raise ValueError(f"{hgvs}: only duplications of 1-3 aa are supported")
        return make_parsed("dup", start, end, inserted_len=dup_len,
                           ref_aa3_start=aa3_start, ref_aa3_end=aa3_end)

    m = re.fullmatch(rf"p\.{AA3_RE}(\d+)delins((?:{AA3_RE})+)", hgvs)
    if m:
        aa3, pos, ins_aa3 = m.group(1), int(m.group(2)), m.group(3)
        if pos < 1:
            raise ValueError(f"{hgvs}: position must be >= 1")
        inserted = parse_inserted(ins_aa3)
        return make_parsed("delins", pos, pos, inserted=inserted,
                           deleted_len=1, inserted_len=len(inserted),
                           ref_aa3_start=aa3, ref_aa3_end=aa3)

    m = re.fullmatch(rf"p\.{AA3_RE}(\d+)_{AA3_RE}(\d+)delins((?:{AA3_RE})+)", hgvs)
    if m:
        aa3_start, start, aa3_end, end, ins_aa3 = m.group(1), int(m.group(2)), m.group(3), int(m.group(4)), m.group(5)
        if start < 1 or end < start:
            raise ValueError(f"{hgvs}: invalid delins interval {start}-{end}")
        deleted_len = end - start + 1
        if not (1 <= deleted_len <= 3):
            raise ValueError(f"{hgvs}: only deletions of 1-3 aa are supported")
        inserted = parse_inserted(ins_aa3)
        return make_parsed("delins", start, end, inserted=inserted,
                           deleted_len=deleted_len, inserted_len=len(inserted),
                           ref_aa3_start=aa3_start, ref_aa3_end=aa3_end)

    m = re.fullmatch(rf"p\.{AA3_RE}(\d+)_{AA3_RE}(\d+)ins((?:{AA3_RE})+)", hgvs)
    if m:
        aa3_start, start, aa3_end, end, ins_aa3 = m.group(1), int(m.group(2)), m.group(3), int(m.group(4)), m.group(5)
        if start < 1 or end < 1:
            raise ValueError(f"{hgvs}: insertion coordinates must be >= 1")
        if end != start + 1:
            raise ValueError(f"{hgvs}: insertions must be between adjacent residues; got {start}_{end}")
        inserted = parse_inserted(ins_aa3)
        return make_parsed("ins", start, end, inserted=inserted,
                           inserted_len=len(inserted),
                           ref_aa3_start=aa3_start, ref_aa3_end=aa3_end)

    raise ValueError(f"Unsupported HGVS protein variant: {hgvs}. "
                     f"Supported: WT, short in-frame del/dup/ins/delins of 1-3 aa.")


def create_seq(hgvs, parsed, wt_seq, trimmed_wt_seq, trim_start, trim_end):
    if parsed["type"] == "wt":
        return trimmed_wt_seq

    start = parsed["start"]
    end = parsed["end"]
    mut_type = parsed["type"]

    if end < trim_start or start > trim_end:
        raise ValueError(f"{hgvs} falls outside the trimmed sequence region {trim_start}-{trim_end}; "
                         f"remove it from mutlist.txt and try again")
    if start < trim_start or end > trim_end:
        raise ValueError(f"{hgvs} overlaps trim boundary {trim_start}-{trim_end}; "
                         f"remove it from mutlist.txt and try again")
    if start < 1 or start > len(wt_seq):
        raise ValueError(f"{hgvs}: start position {start} outside sequence length {len(wt_seq)}")
    if end < 1 or end > len(wt_seq):
        raise ValueError(f"{hgvs}: end position {end} outside sequence length {len(wt_seq)}")

    wt_start = wt_seq[start - 1]
    wt_end = wt_seq[end - 1]
    expected_start = aa3_to_1(parsed["ref_aa3_start"])
    expected_end = aa3_to_1(parsed["ref_aa3_end"])

    if wt_start != expected_start:
        raise ValueError(f"{hgvs}: WT mismatch at start position {start}. "
                         f"HGVS says {parsed['ref_aa3_start']} ({expected_start}), sequence has {wt_start}")
    if wt_end != expected_end:
        raise ValueError(f"{hgvs}: WT mismatch at end position {end}. "
                         f"HGVS says {parsed['ref_aa3_end']} ({expected_end}), sequence has {wt_end}")

    local_start = start - trim_start
    local_end = end - trim_start + 1

    if mut_type == "del":
        return trimmed_wt_seq[:local_start] + trimmed_wt_seq[local_end:]
    if mut_type == "dup":
        duplicated = trimmed_wt_seq[local_start:local_end]
        return trimmed_wt_seq[:local_end] + duplicated + trimmed_wt_seq[local_end:]
    if mut_type == "delins":
        return trimmed_wt_seq[:local_start] + parsed["inserted"] + trimmed_wt_seq[local_end:]
    if mut_type == "ins":
        insert_at = local_start + 1
        return trimmed_wt_seq[:insert_at] + parsed["inserted"] + trimmed_wt_seq[insert_at:]
 
    raise ValueError(f"Unhandled mutation type: {mut_type}")

def main():
    parser = argparse.ArgumentParser(
        description="Create trimmed WT/mutant protein FASTAs from a WT FASTA and mutlist, "
                    "deduplicate identical output sequences, write unique FASTAs and variant_map.")
    parser.add_argument("-f", "--fasta", required=True, help="Input WT FASTA")
    parser.add_argument("-m", "--mutlist", required=True, help="Input mutlist, one HGVS per line")
    parser.add_argument("-u", "--uniprot", required=True, help="UniProt accession code")
    parser.add_argument("-s", "--start", required=True, type=int, help="Trim start in WT numbering")
    parser.add_argument("-e", "--end", required=True, type=int, help="Trim end in WT numbering (inclusive)")
    parser.add_argument("-d", "--dir", required=True, help="Output directory for deduplicated FASTA files")
    parser.add_argument("-o", "--out", required=True, help="Output CSV variant_map with one row per WT/mutation entry")
    args = parser.parse_args()

    wt_fasta = args.fasta
    mutlist = args.mutlist
    uniprot_ac = args.uniprot
    trim_start = args.start
    trim_end = args.end
    unique_dir = Path(args.dir)
    out_variant_map = Path(args.out)

    if trim_start < 1:
        raise ValueError("trim_start must be >= 1")
    if trim_end < trim_start:
        raise ValueError("trim_end must be >= trim_start")

    wt_seq = ""
    with open(wt_fasta) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(">"):
                continue
            wt_seq += line
    if not wt_seq:
        raise ValueError(f"No FASTA sequence found in {wt_fasta}")
    if trim_end > len(wt_seq):
        raise ValueError(f"Trim end {trim_end} exceeds WT sequence length {len(wt_seq)} for {uniprot_ac}")
    trimmed_wt_seq = wt_seq[trim_start - 1:trim_end]

    variants_df = pd.read_csv(mutlist, header=None, keep_default_na=False)
    variants = [str(v).strip() for v in variants_df[0].tolist() if str(v).strip()]
    all_variants = ["WT"] + variants

    groups = {}
    rows = []

    for hgvs in all_variants:
        parsed = variant_parse(hgvs)
        out_seq = create_seq(hgvs, parsed, wt_seq, trimmed_wt_seq, trim_start, trim_end)
        seq_id = hashlib.sha1(out_seq.encode()).hexdigest()[:8]
        if seq_id not in groups:
            groups[seq_id] = {"sequence": out_seq, "representative_hgvs": hgvs}
        
        rows.append({"hgvs": hgvs,
                     "seq_id": seq_id,
                     "representative_hgvs": groups[seq_id]["representative_hgvs"],
                     "is_representative": hgvs == groups[seq_id]["representative_hgvs"],
                     "unique_fasta": str(unique_dir / f"{seq_id}.fasta"),
                     "uniprot_ac": uniprot_ac,
                     "trim_start": trim_start,
                     "trim_end": trim_end,
                     "wt_length": len(wt_seq),
                     "trimmed_wt_length": len(trimmed_wt_seq),
                     "output_length": len(out_seq),
                     "type": parsed["type"],
                     "global_start": parsed["start"],
                     "global_end": parsed["end"],
                     "deleted_len": parsed["deleted_len"],
                     "inserted_len": parsed["inserted_len"],
                     "inserted_seq": parsed["inserted"]})

    unique_dir.mkdir(parents=True, exist_ok=True)
    out_variant_map.parent.mkdir(parents=True, exist_ok=True)

    for seq_id, group in groups.items():
        out_fasta = unique_dir / f"{seq_id}.fasta"
        header = f"{uniprot_ac}|{group['representative_hgvs']}|{seq_id}"

        with open(out_fasta, "w") as fh:
            fh.write(f">{header}\n")
            for i in range(0, len(group["sequence"]), 60):
                fh.write(group["sequence"][i:i + 60] + "\n")

    pd.DataFrame(rows).to_csv(out_variant_map, index=False)
    print(f"Wrote {len(groups)} unique sequence FASTA file(s) from {len(all_variants)} total entries "
          f"(WT + {len(variants)} mutations)", file=sys.stderr)

if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"ERROR: {type(e).__name__}: {e}", file=sys.stderr)
        sys.exit(1)

