#!/usr/bin/env python3

import argparse
import re
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.SeqUtils import seq1


AA3 = r"(?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val)"

HGVS_RE = re.compile(rf"^p\.(?P<ref_start>{AA3})(?P<start>\d+)"
                     rf"(?:_(?P<ref_end>{AA3})(?P<end>\d+))?"
                     rf"(?P<type>delins|del|dup|ins)(?P<inserted>(?:{AA3})+)?$")


@dataclass(frozen=True)
class Variant:
    hgvs: str
    type: str
    start: int | None = None
    end: int | None = None
    inserted: str = ""
    deleted_len: int = 0
    inserted_len: int = 0
    ref_start: str | None = None
    ref_end: str | None = None


def read_fasta(path):
    record = SeqIO.read(path, "fasta")
    return str(record.seq).upper()


def parse_variant(hgvs):
    if hgvs == "WT":
        return Variant(hgvs="WT", type="wt")

    match = HGVS_RE.fullmatch(hgvs)
    if not match:
        raise ValueError(f"Unsupported HGVS protein variant: {hgvs}. "
                          "Supported: short in-frame del, dup, ins and delins variants of 1-3 aa.")

    start = int(match["start"])
    end = int(match["end"]) if match["end"] else start
    variant_type = match["type"]
    ref_start = match["ref_start"]
    ref_end = match["ref_end"] or ref_start
    inserted_aa3 = match["inserted"] or ""

    if start < 1 or end < start:
        raise ValueError(f"{hgvs}: invalid coordinates {start}-{end}")

    if variant_type == "ins" and (match["end"] is None or end != start + 1):
        raise ValueError(f"{hgvs}: insertions must be between adjacent residues")

    span = end - start + 1

    if variant_type in {"del", "dup", "delins"} and not 1 <= span <= 3:
        raise ValueError(f"{hgvs}: only variants affecting 1-3 residues are supported")

    if variant_type in {"ins", "delins"}:
        if not inserted_aa3:
            raise ValueError(f"{hgvs}: inserted sequence is missing")

        inserted = seq1(inserted_aa3)

        if not 1 <= len(inserted) <= 3:
            raise ValueError(f"{hgvs}: only insertions of 1-3 residues are supported")
    else:
        if inserted_aa3:
            raise ValueError(f"{hgvs}: unexpected inserted sequence")
        inserted = ""

    deleted_len = span if variant_type in {"del", "delins"} else 0
    inserted_len = span if variant_type == "dup" else len(inserted)

    return Variant(hgvs=hgvs,
                  type=variant_type,
                  start=start,
                  end=end,
                  inserted=inserted,
                  deleted_len=deleted_len,
                  inserted_len=inserted_len,
                  ref_start=ref_start,
                  ref_end=ref_end)


def validate_variant(variant, sequence, trim_start, trim_end):
    if variant.type == "wt":
        return

    if not 1 <= variant.start <= variant.end <= len(sequence):
        raise ValueError(f"{variant.hgvs}: coordinates {variant.start}-{variant.end} outside sequence length {len(sequence)}")

    if variant.start < trim_start or variant.end > trim_end:
        raise ValueError(f"{variant.hgvs} is not fully contained within the selected region {trim_start}-{trim_end}")

    for position, reference in [(variant.start, variant.ref_start), (variant.end, variant.ref_end)]:
        observed = sequence[position - 1]
        expected = seq1(reference)

        if observed != expected:
            raise ValueError(f"{variant.hgvs}: WT mismatch at position {position}. "
                             f"HGVS says {reference} ({expected}), sequence has {observed}")

def apply_variant(sequence, variant):
    if variant.type == "wt":
        return sequence

    start = variant.start - 1
    end = variant.end

    match variant.type:
        case "del":
            return sequence[:start] + sequence[end:]
        case "dup":
            duplicated = sequence[start:end]
            return sequence[:end] + duplicated + sequence[end:]
        case "delins":
            return sequence[:start] + variant.inserted + sequence[end:]
        case "ins":
            return sequence[:variant.start] + variant.inserted + sequence[variant.start:]
        case _:
            raise ValueError(f"Unsupported variant type: {variant.type}")


def main():
    parser = argparse.ArgumentParser(description="Generate full-length WT and indel FASTAs, deduplicate identical sequences and write variant metadata.")
    parser.add_argument("-f", "--fasta", required=True, type=Path, help="Input WT FASTA")
    parser.add_argument("-m", "--mutlist", required=True, type=Path, help="Input mutlist, one HGVS variant per line")
    parser.add_argument("-u", "--uniprot", required=True, help="UniProt accession")
    parser.add_argument("-s", "--start", required=True, type=int, help="Start of structural region in WT numbering")
    parser.add_argument("-e", "--end", required=True, type=int, help="End of structural region in WT numbering")
    parser.add_argument("-b", "--bounds-dir", required=True, type=Path, help="Output directory for representative trim bounds")
    parser.add_argument("-d", "--dir", required=True, type=Path, help="Output directory for unique FASTAs")
    parser.add_argument("-o", "--out", required=True, type=Path, help="Output variant_map CSV")
    args = parser.parse_args()

    wt_seq = read_fasta(args.fasta)

    if args.start < 1 or args.end < args.start:
        raise ValueError(f"Invalid structural region {args.start}-{args.end}")
    if args.end > len(wt_seq):
        raise ValueError(f"Structural region ends at {args.end}, but {args.uniprot} is only {len(wt_seq)} residues long")

    mutlist = pd.read_csv(args.mutlist, header=None, names=["hgvs"], dtype=str, keep_default_na=False)
    mutlist["hgvs"] = mutlist["hgvs"].str.strip()
    variants = mutlist.loc[(mutlist["hgvs"] != "") & (mutlist["hgvs"] != "WT"), "hgvs"].drop_duplicates().tolist()
    all_variants = ["WT", *variants]

    representatives = {}
    rows = []
    trimmed_wt_length = args.end - args.start + 1

    for hgvs in all_variants:
        variant = parse_variant(hgvs)
        validate_variant(variant, wt_seq, args.start, args.end)
        mutant_seq = apply_variant(wt_seq, variant)
        delta = variant.inserted_len - variant.deleted_len

        if mutant_seq not in representatives:
            representatives[mutant_seq] = {"hgvs": hgvs,
                                           "id": "WT" if hgvs == "WT" else hgvs.removeprefix("p."),
                                           "trim_start": args.start,
                                           "trim_end": args.end + delta}

        representative = representatives[mutant_seq]

        rows.append({
            "hgvs": hgvs,
            "representative_id": representative["id"],
            "representative_hgvs": representative["hgvs"],
            "is_representative": hgvs == representative["hgvs"],
            "unique_fasta": str(args.dir / f"{representative['id']}.fasta"),
            "uniprot_ac": args.uniprot,
            "trim_start": args.start,
            "trim_end": args.end,
            "variant_trim_start": args.start,
            "variant_trim_end": args.end + delta,
            "full_length_wt_length": len(wt_seq),
            "full_length_variant_length": len(mutant_seq),
            "trimmed_wt_length": trimmed_wt_length,
            "trimmed_variant_length": trimmed_wt_length + delta,
            "type": variant.type,
            "global_start": variant.start,
            "global_end": variant.end,
            "deleted_len": variant.deleted_len,
            "inserted_len": variant.inserted_len,
            "inserted_seq": variant.inserted})

    args.dir.mkdir(parents=True, exist_ok=True)
    args.bounds_dir.mkdir(parents=True, exist_ok=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)

    for sequence, representative in representatives.items():
        fasta = args.dir / f"{representative['id']}.fasta"
        fasta.write_text(f">{args.uniprot}|{representative['hgvs']}\n{sequence}\n")
        bounds = args.bounds_dir / f"{representative['id']}.txt"
        bounds.write_text(f"{representative['trim_start']} {representative['trim_end']}\n")

    pd.DataFrame(rows).to_csv(args.out, index=False)

    print(f"Wrote {len(representatives)} unique full-length FASTAs "
          f"from {len(all_variants)} total entries.")

if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        raise SystemExit(f"ERROR: {type(e).__name__}: {e}")