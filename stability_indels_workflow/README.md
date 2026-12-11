# Stability indels workflow

Snakemake pipeline for modelling short in-frame protein indels with AlphaFold2, trimming the predicted structures, assessing model quality with PROCHECK, performing Rosetta Relax, and generating a final summary table.

## Before you start

Run this on **bioinfo03**.

Make sure the workflow directory contains the following:

   ```text
    ├── Snakefile
    ├── config.yaml
    ├── clean.sh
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

## Workflow
The WT models are generated and checked first. A Red pre-Relax PROCHECK classification in any WT model stops variant modelling.

For each WT and variant sequence, the pipeline:
1. Generates five ranked AlphaFold2 models from the full-length sequence.
2. Trims each model to the region defined in `model.csv`.
3. Assesses the quality of all five trimmed models with PROCHECK.
4. Performs Rosetta Relax using the trimmed AF2 structures.
5. Selects the three lowest-scoring relaxed structures and assesses them with PROCHECK.
6. Calculates ΔpLDDT and length-normalized Rosetta ΔΔG relative to WT.
7. Generates the final summary table.

The PROCHECK quality classification criteria were adapted from the [`ELELAB/mutatex_pipelines`](https://github.com/ELELAB/mutatex_pipelines) repository.

## Run

⚠️ Before running, check which GPU is available and set `gpu_devices` in `config.yaml` accordingly.

- From the workflow directory:

    ```text
    module load python
    tsp -N 12 snakemake -s Snakefile --cores 12
    ```
After the run:

   ```text
   bash clean.sh
   ```

## Output

- Table reporting ΔpLDDT, length-normalized Rosetta ΔΔG (REU), and pre- and post-Relax PROCHECK classifications for each indel variant.

    ```text
    output_folder/results/indel_summary.csv
   ```
### Additional intermediate outputs include:

- output_folder/af2_models/
- output_folder/trimmed_af2_models/
- output_folder/procheck/
- output_folder/rosetta_relax/
- output_folder/wt_qc/
- output_folder/relaxed_top3/
- output_folder/procheck_relaxed/

⚠️ `clean.sh` compresses large intermediate outputs, including auxiliary PROCHECK files before and after Relax, and removes AlphaFold2 result pickle files that are not required for downstream analysis. Run it only after completion. Restore required archived files before rerunning affected steps.
