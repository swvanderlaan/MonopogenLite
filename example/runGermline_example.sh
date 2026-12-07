#!/bin/bash
#SBATCH --job-name=mpg_germline
#SBATCH --output=mpg_germline_%A_%a.out
#SBATCH --error=mpg_germline_%A_%a.err
#SBATCH --array=1-23           # one task per chromosome: 1-22, and 23 = X
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8      # matches --nthreads below
#SBATCH --mem=32G              # shared between the Beagle runs (see README, germline)
#SBATCH --time=12:00:00
#SBATCH --mail-type=FAIL
# #SBATCH --mail-user=<your-email>
# Add your cluster's partition and account here, e.g. #SBATCH --partition=standard and #SBATCH -A <account>.

# Example: MonopogenLite germline, one chromosome per SLURM array task, all samples of a study together.
# Run runPreprocess_example.sh for every sample first. Submit from the folder where the SLURM logs should go:
#   sbatch example/runGermline_example.sh

set -euo pipefail

MPG="/path/to/MonopogenLite"                       # the MonopogenLite repository
STUDY_DIR="/path/to/study"                         # holds the monopogen_<sample ID> folders from preProcess
REFERENCE="/path/to/GRCh38/genome.fa"              # the reference the BAMs were aligned to
IMPUTATION_PANEL="${MPG}/resources"                # see README, Installation: reference genome and imputation panel
REGIONS="${MPG}/example/regions_example.lst"     # one line per region; see README, germline

# micromamba activate monopogen        # or: conda activate monopogen

CHROMOSOME="${SLURM_ARRAY_TASK_ID}"
if [ "$CHROMOSOME" = "23" ]; then
    CHROMOSOME="X"
fi

python "${MPG}/src/MonopogenLite.py" germline \
    --chromosome "$CHROMOSOME" \
    --region "$REGIONS" \
    --out "$STUDY_DIR" \
    --preprocess-dir "$STUDY_DIR" \
    --reference "$REFERENCE" \
    --imputation-panel "$IMPUTATION_PANEL" \
    --app-path "${MPG}/apps" \
    --nthreads 8
