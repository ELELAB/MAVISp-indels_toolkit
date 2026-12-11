#!/usr/bin/env bash
set -euo pipefail

AF2_DIR="output_folder/af2_models"
PROCHECK_DIR="output_folder/procheck"
PROCHECK_RELAXED_DIR="output_folder/procheck_relaxed"
ROSETTA_DIR="output_folder/rosetta_relax"

zip_and_remove() {
    local archive="$1"
    shift
    local files=("$@")

    if (( ${#files[@]} > 0 )); then
        echo "Zipping $archive"
        zip -q "$archive" "${files[@]}"

        if zip -T "$archive" >/dev/null; then
            rm -f "${files[@]}"
        else
            echo "ERROR: $archive failed integrity test"
            exit 1
        fi
    fi
}

zip_dir_and_remove() {
    local archive="$1"
    local dir="$2"

    if [[ -d "$dir" ]]; then
        echo "Zipping $archive"
        zip -qr "$archive" "$dir"

        if zip -T "$archive" >/dev/null; then
            rm -rf "$dir"
        else
            echo "ERROR: $archive failed integrity test"
            exit 1
        fi
    fi
}

find "$AF2_DIR" -mindepth 2 -maxdepth 2 -type d | while read -r model_dir; do
    echo "Processing $model_dir"

    (
        cd "$model_dir"
        shopt -s nullglob

        relaxed=(relaxed_model_*_pred_*.pdb relaxed_model_*_pred_*.cif)
        zip_and_remove relaxed_models.zip "${relaxed[@]}"

        unrelaxed=(unrelaxed_model_*_pred_*.pdb unrelaxed_model_*_pred_*.cif)
        zip_and_remove unrelaxed_models.zip "${unrelaxed[@]}"

        ranked=(ranked_*.pdb ranked_*.cif)
        zip_and_remove ranked_models.zip "${ranked[@]}"

        confidences=(confidence_model_*_pred_*.json)
        zip_and_remove confidences.zip "${confidences[@]}"

        features=(features.pkl)
        zip_and_remove features.zip "${features[@]}"

        zip_dir_and_remove msas.zip msas

        result_pkls=(result_model_*_pred_*.pkl)
        if (( ${#result_pkls[@]} > 0 )); then
            echo "Removing result_model PKLs"
            rm -f "${result_pkls[@]}"
        fi
    )
done

find "$PROCHECK_DIR" "$PROCHECK_RELAXED_DIR" -mindepth 2 -maxdepth 2 -type d | while read -r model_dir; do
    echo "Processing $model_dir"

    (
        cd "$model_dir"
        shopt -s nullglob

        auxiliary=(
            *.ps
            *.log
            *.lan
            *.nb
            *.new
            *.out
            *.pln
            *.rin
            *.sco
            *.sdh
            procheck.prm
        )

        zip_and_remove auxiliary.zip "${auxiliary[@]}"
    )
done

find "$ROSETTA_DIR" -mindepth 1 -maxdepth 1 -type d | while read -r model_dir; do
    echo "Processing $model_dir"

    (
        cd "$model_dir"
        shopt -s nullglob

        rosetta_out=(af_relax.out)
        zip_and_remove af_relax_out.zip "${rosetta_out[@]}"
    )
done
