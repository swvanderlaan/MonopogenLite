#!/bin/bash
#SBATCH --job-name=mpg_preprocess
#SBATCH --output=mpg_preprocess_%A_%a.out
#SBATCH --error=mpg_preprocess_%A_%a.err
#SBATCH --array=1-2            # one task per line of SAMPLES; set to 1-<number of samples>
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8      # matches --nthreads below: chromosomes filtered in parallel
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --mail-type=FAIL
# #SBATCH --mail-user=<your-email>
# Add your cluster's partition and account here, e.g. #SBATCH --partition=standard and #SBATCH -A <account>.

# Example: MonopogenLite preProcess, one sample per SLURM array task.
# Submit from the folder where the SLURM logs should go:  sbatch example/runPreprocess_example.sh
#
# SAMPLES is a comma-separated file with one line per sample: sample ID and path to a sorted, indexed BAM.
# Sample IDs may only contain letters, digits, '.', '_' and '-'. For example:
#   sampleA,/path/to/sampleA/outs/possorted_genome_bam.bam
#   sampleB,/path/to/sampleB/outs/possorted_genome_bam.bam
# Every sample gets its own folder STUDY_DIR/monopogen_<sample ID>; germline later reads all of them.

set -euo pipefail

MPG="/path/to/MonopogenLite"          # the MonopogenLite repository
SAMPLES="/path/to/study/samples.csv"
STUDY_DIR="/path/to/study"
PLATFORM="10x"                        # 10x, smartseq2 or celseq2
UMI_OPTION=""                         # "--umi-collapse" for CEL-Seq2 (see README, Duplicate reads)

# micromamba activate monopogen        # or: conda activate monopogen

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SAMPLES")
SAMPLE_ID="${LINE%%,*}"
echo "$LINE" > "${STUDY_DIR}/${SAMPLE_ID}.bam.lst"

python "${MPG}/src/MonopogenLite.py" preProcess \
    --bamFile "${STUDY_DIR}/${SAMPLE_ID}.bam.lst" \
    --out "${STUDY_DIR}/monopogen_${SAMPLE_ID}" \
    --platform-library "$PLATFORM" \
    --max-mismatch 3 \
    --nthreads 8 \
    $UMI_OPTION
