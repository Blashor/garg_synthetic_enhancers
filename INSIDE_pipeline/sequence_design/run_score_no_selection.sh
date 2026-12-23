#!/bin/bash

#SBATCH --partition=gpu
#SBATCH --job-name=INSIDE_score
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --gpus-per-task=a5000:1
#SBATCH --time=2-00:00:00
#SBATCH --mem=100G
#SBATCH --output=score_no_selection_%j.out
#SBATCH --error=score_no_selection_%j.err

module load miniconda
conda activate /gpfs/gibbs/project/garg/bmt26/conda_pkgs/basenji_gpu


basenji="/home/bmt26/garg/basenji/basenji-master"
setup="setup_cluster140.json"
mkdir -p inputs outputs

# sequence edits
masks="inputs/INSIDE_jun13__gen1_evolution_masks.txt"
orientation="inputs/INSIDE_jun13__swap_flip.txt"
slides="inputs/INSIDE_jun13_G90_motif_slide.txt"

python s7E_gen1_motif_masks.py "$masks"
python s9E_edit_inside_orientation.py "$orientation"
python s10C_edit_inside_motif_slide.py "$slides"

# score all four datasets
python INSIDE_score_parents_no_selection.py "$setup" "$masks" cluster_mar_28 "$basenji" "outputs/S7E_cluster_mar_28.out"
python INSIDE_score_parents_no_selection.py "$setup" "$masks" ce_concord_v4_3 "$basenji" "outputs/S7E_ce_concord_v4_3.out"
python INSIDE_score_parents_no_selection.py "$setup" "$orientation" cluster_mar_28 "$basenji" "outputs/S9E_cluster_mar_28.out"
python INSIDE_score_parents_no_selection.py "$setup" "$slides" cluster_mar_28 "$basenji" "outputs/S10C_cluster_mar_28.out"
