#!/bin/bash
#SBATCH --partition=ycga
#SBATCH --job-name=trimvec
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=128GB
#SBATCH --output=0901trimvec_rna2.txt
#SBATCH --error=0901trimvec_rna2.err
#SBATCH --mail-user=joanna.wypasek@yale.edu
#SBATCH --mail-type=ALL

module load cutadapt

set -euo pipefail

# ============================================================
# USER PARAMETERS
# ============================================================

# Input FASTQ files
R1="RNA3_demux_R1_val_1.fq.gz"
R2="RNA3_demux_R2_val_2.fq.gz"

# Vector sequences
R1_VECTOR="GATCTAGAGCATGCACCGGT"
R2_VECTOR="GCCGGCCGAATTCGTCGAC"

# Maximum allowed error rate for vector matching
ERROR_RATE="0.1"

# Output prefix
PREFIX="RNA3"


# ============================================================
# TRIM VECTOR
# ============================================================

cutadapt \
    -g "^${R1_VECTOR}" \
    -G "^${R2_VECTOR}" \
    -e "${ERROR_RATE}" \
    --discard-untrimmed \
    --pair-filter=any \
    -o "${PREFIX}_R1.trimmed.fastq.gz" \
    -p "${PREFIX}_R2.trimmed.fastq.gz" \
    "${R1}" \
    "${R2}"


# ============================================================
# DONE
# ============================================================

echo ""
echo "Trimming complete."
echo "R1 output: ${PREFIX}_R1.trimmed.fastq.gz"
echo "R2 output: ${PREFIX}_R2.trimmed.fastq.gz"