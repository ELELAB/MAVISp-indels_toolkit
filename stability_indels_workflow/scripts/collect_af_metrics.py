#!/usr/bin/env python3

import argparse
from pathlib import Path

import pandas as pd
from Bio.PDB import PDBParser


def mean_plddt(pdb_file):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("model", pdb_file)

    plddt = [atom.get_bfactor()
             for atom in structure.get_atoms()
             if atom.get_name() == "CA"]

    if not plddt:
        raise ValueError(f"No CA atoms found in {pdb_file}")

    return pd.Series(plddt).mean()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--trimmed-dir", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    trimmed_dir = Path(args.trimmed_dir)

    pdb_files = sorted(trimmed_dir.glob("ranked_*.pdb"),
                       key=lambda p: int(p.stem.split("_")[1]))

    if not pdb_files:
        raise FileNotFoundError(f"No ranked_*.pdb files found in {trimmed_dir}")

    metrics = pd.DataFrame({"model": [p.stem for p in pdb_files],
                            "mean_plddt": [mean_plddt(p) for p in pdb_files]})

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    metrics.to_csv(out, index=False)


if __name__ == "__main__":
    main()
