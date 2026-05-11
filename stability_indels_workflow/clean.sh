#!/usr/bin/env bash
set -euo pipefail

AF2_DIR="output_folder/af2_models"

zip_and_remove() {
    local archive="$1"
    shift

    local files=("$@")

    if (( ${#files[@]} > 0 )); then
        echo "  Zipping ${archive}"

        zip -q "$archive" "${files[@]}"

        # Test archive before deleting originals
        if zip -T "$archive" >/dev/null; then
            rm -f "${files[@]}"
            echo "  Removed originals for ${archive}"
        else
            echo "  ERROR: zip test failed for ${archive}; originals were NOT removed"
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

        pkl_files=(result_model_*_pred_*.pkl features.pkl)
        if (( ${#pkl_files[@]} > 0 )); then
            echo "  Removing PKL files"
            rm -f "${pkl_files[@]}"
        fi

        if [[ -f pkl_results.zip ]]; then
            echo "  Removing existing pkl_results.zip"
            rm -f pkl_results.zip
        fi
    )

    echo "Done $model_dir"
done
