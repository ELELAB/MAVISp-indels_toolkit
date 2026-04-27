# Stability indels workflow

Snakemake pipeline for modelling short in-frame protein indels with AlphaFold2, performing Rosetta relax on trimmed variant structures, and generating a final summary table.

## Before you start

Run this on **bioinfo03**.

Make sure the workflow directory contains the following:

   ```text
    ├── Snakefile
    ├── config.yaml
    ├── input/
    │   ├── model.csv
    │   └── mutlist.txt
    └── scripts/
   ```

## Input files
1. `input/model.csv:` single-row table describing the protein and trim boundaries.

Expected columns: `protein`, `uniprot_ac`, `start`, `end`

*Example:*

| protein    | uniprot_ac | start | end |
| ---------- | ---------- | ----- | --- |
| MY_PROTEIN |   P12345   |   1   | 250 |

2. `input/mutlist.txt:` one HGVS protein variant per line.

*Example:*

   ```text
    p.Pro26del
    p.Pro27del
    p.Gly30_Val31delinsAla
   ```
⚠️ **The pipeline only supports in-frame insertions, deletions, delins, and duplications of up to 3 amino acids.** 

## Run

⚠️ Before running, check which GPU is available and set `gpu_devices` in `config.yaml` accordingly.

- From the workflow directory:

    ```text
    tsp -N 8 snakemake -s Snakefile --cores 8
    ```
After the run:

   ```text
   bash clean.sh
   ```

## Output

- Table reporting the ΔplDDT and ΔΔG in REU upon indel mutation.

    ```text
    output_folder/results/indel_summary.csv
   ```
