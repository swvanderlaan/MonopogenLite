#!/bin/bash

#SBATCH --job-name=mpg_preprocess       # Job name
#SBATCH --output=/path/to/projects/molqtl_scrnaseq/monopogen/mpg_preprocess_%A_%a.out     # Standard output log file
#SBATCH --error=/path/to/projects/molqtl_scrnaseq/monopogen/mpg_preprocess_%A_%a.err   # Error log
#SBATCH --array=0-49   # Array range (adjust based on the size of SAMPLE_LIST)
#SBATCH --ntasks=1     # Number of tasks
#SBATCH --cpus-per-task=8  # Number of CPU cores per task
#SBATCH --mem=8G                    # Memory per node (specify in GB)
#SBATCH --time=01:00:00              # Time limit (HH:MM:SS)
#SBATCH --mail-type=END,FAIL          # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=<your-email>      # Where to send mail

# Description: 
# Run preProcess of Monopogen on the provided BAM files.
# It will try to run all the samples sequentially using the --mem and --time 
# provided in the SLURM header.
# 
# Change log:
# v1.1.1. 2024-09-18. Changed reference to MonopogenLite.
# v1.0.0. 2024-09-11. Initial version.
# Version: 1.1.1
# Author: Sander W. van der Laan
# Date: 2024-09-18
# Usage: sbatch runPreprocess.sh
# Arguments:
#   --help, -h  Show this help message

# Setting some variables for the script
# macOS
# MPG="$HOME/git/Monopogen"
# HPC
MPG="/hpc/local/Rocky8/dhl_ec/software/MonopogenLite"
PROJECT_DIR="/path/to/projects/molqtl_scrnaseq"

# Samples to process
SAMPLE_LIST=("SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID" "SAMPLE_ID" 
             "SAMPLE_ID" "SAMPLE_ID")

# Argument validation and help
if [ "$1" == "--help" ] || [ "$1" == "-h" ]; then
    echo "Usage: sbatch runPreprocess.sh" >&2
    exit 0
elif [ $# -gt 0 ]; then
    echo "Invalid argument. Usage: sbatch runPreprocess.sh" >&2
    exit 1
fi

echo "Monopogen: Preprocessing BAM files"

# Load the required conda environment and check if conda activate was successful
echo "Loading required mamba environment containing the monopogen installation..."
eval "$(conda shell.bash hook)"
conda activate monopogen

if [ $? -ne 0 ]; then
    echo "Error: Failed to activate monopogen environment." >&2
    exit 1
fi
echo "> Checking existence of relevant apps..."
samtools --version
bcftools --version
vcftools --version
bgzip --version
java -version

echo ""
echo "> running MonopogenLite"

# Get the sample for the current array task
SAMPLE=${SAMPLE_LIST[$SLURM_ARRAY_TASK_ID]}
echo "  - preProcessing Monopogen for sample ${SAMPLE}..."

# Define the file name for each sample (e.g., SAMPLE.bam.lst)
FILENAME="${SAMPLE}.bam.lst"

# Create the line with sample-specific information
LINE="${SAMPLE},/path/to/ae_data/raw/post_alignment_output/${SAMPLE}/small_sam/item-1/${SAMPLE}_merged.bam"

# Write the line to the file
echo "$LINE" > "${PROJECT_DIR}/monopogen/${SAMPLE}.bam.lst"

# Print confirmation
echo "  - file $FILENAME has been created..."

# Run MonopogenLite preProcess for this sample
echo "  - running MonopogenLite preProcess for sample ${SAMPLE}..."
python ${MPG}/src/MonopogenLite.py preProcess \
    --bamFile ${PROJECT_DIR}/monopogen/${SAMPLE}.bam.lst --out ${PROJECT_DIR}/monopogen/monopogen_${SAMPLE} \
    --app-path ${MPG}/apps \
    --max-mismatch 3 \
    --nthreads 8 \
    --platform-library celseq2 --verbose

echo "Wow. That was a lot. Let's have a beer, buddy!"

# Deactivate the conda environment
conda deactivate

# The MonopogenLite preProcess script has the following options:

# python src/MonopogenLite.py  preProcess --help
# usage: MonopogenLite.py preProcess [-h] -b BAMFILE [-o OUT] -a APP_PATH [-m MAX_MISMATCH] [-t NTHREADS] -l {10x,smartseq2,celseq2}
#                                    [-v] [-d]

# Preprocess of BAM files including removing reads with high alignment mismatches. Default mismatch threshold is 3.

# optional arguments:
#   -h, --help            show this help message and exit
#   -b BAMFILE, --bamFile BAMFILE
#                         The comma-separated listf of bam-files for the study sample. The first column should have the sampleID, and
#                         the second column the location of the corresponding bam-file. The bam-files should be sorted and indexed.
#                         If there are multiple samples, each row with each sample. Required. (default: None)
#   -o OUT, --out OUT     The output directory. The output will be saved in the output directory. Required. (default: None)
#   -a APP_PATH, --app-path APP_PATH
#                         The app library paths used in the tool. The app library paths should include (a symlink to) beagle. Also
#                         see wiki for installation instructions of relevant tools (samtools, bcftools, bgzip, and java). Required.
#                         (default: None)
#   -m MAX_MISMATCH, --max-mismatch MAX_MISMATCH
#                         The maximal alignment mismatch allowed in one reads for variant calling. Default is 3. (default: 3)
#   -t NTHREADS, --nthreads NTHREADS
#                         Number of threads used for SNVs calling. Default is 1. (default: 1)
#   -l {10x,smartseq2,celseq2}, --platform-library {10x,smartseq2,celseq2}
#                         The platform library used for sequencing. This can be 10x, smartseq2, or celseq2. Required. (default: None)
#   -v, --verbose         Increase output verbosity. (default: False)
#   -d, --debug           For debugging, specifically for installed tools. (default: False)