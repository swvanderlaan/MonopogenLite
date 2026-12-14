#!/usr/bin/env python3
"""
The main interface of MonopgenLite.

MonopogenLite is a lightweight version of Monopogen, a tool for single-cell variant calling and phasing.
It is designed to perform germline variant calling and phasing from single-cell sequencing data.
It is a simplified version of Monopogen, focusing on germline variant calling and phasing, since 
de novo calling of variants is not feasible with most single-cell sequencing data. 

Subcommands and main arguments (see `MonopogenLite.py <subcommand> --help` for all):
  preProcess (per sample):
    - `--bamFile`: Comma-separated file with sampleID and BAM path per line.
    - `--out`: Output directory for this sample (filtered BAMs per chromosome in OUT/Bam/).
    - `--platform-library`: 10x, smartseq2 or celseq2; sets read group fields and where --umi-collapse finds the UMI.
    - `--max-mismatch`: Reads with this many or more mismatches are removed (default 3).
    - `--min-read-length`: Minimum read length (default 30).
    - `--umi-collapse`: Collapse PCR duplicates by UMI (recommended for CEL-Seq2; not needed for 10x, whose duplicates are flagged).
  germline (per chromosome, all samples of a study together):
    - `--chromosome`: 1-22 or X.
    - `--region`: Region file; all regions of the chromosome are processed.
    - `--out`: Study folder; the per-chromosome BAM lists are built from the preProcess folders in it (see `--preprocess-dir`).
    - `--reference`: Reference genome FASTA file.
    - `--imputation-panel`: Directory with the imputation panel VCF per chromosome.
    - `--step`: varScan, varProb, varPhasing or all (default).
  Both:
    - `--app-path`: Directory containing beagle.jar.
    - `--nthreads`, `--verbose`, `--debug`.
Returns:
    - pre-processed BAM files in the specified output directory needed for germline variant calling.
    - Germline variant calling and phasing results in the specified output directory.
    - Job scripts for each region processed, which can be run in parallel.

This script is part of the MonopogenLite project, which is licensed under the MIT License.

"""

# Importing the required libraries
# Unused imports (shutil, glob, re, time, multiprocessing as mp, pandas, numpy, gzip, VariantFile, a second
# pysam) and the LIB_PATH/PIPELINE_BASEDIR/CFG_DIR globals (pointing to folders that do not exist) were removed -- 2026-12-07
import argparse # parser for command-line options, arguments and sub-commands
import sys # system-specific parameters and functions
import os # operating system dependent functionality
import logging # logging module
import re # regular expressions; checks sample IDs
import shlex # quote the command line for the job script header
import shutil # shutil.which() looks programs up on PATH
import hashlib # checksum of beagle.jar
from datetime import datetime
import subprocess # run shell commands
from multiprocessing import Pool
from pathlib import Path

# import libraries to handle BAM files
import pysam # handle BAM files

# import submodules
# from bamProcess import * 
from germline import *

# Version and license information
VERSION_NAME = 'MonopogenLite'
VERSION = '1.4.22'
VERSION_DATE = '2026-12-14'
COPYRIGHT = 'Copyright 1979-2026. Jinzhuang Dou | jdou1 [at] mdanderson [dot] org; Sander W. van der Laan | s.w.vanderlaan [at] gmail [dot] com | https://vanderlaanand.science.'
COPYRIGHT_TEXT = '''
The MIT License (MIT).

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and 
associated documentation files (the "Software"), to deal in the Software without restriction, 
including without limitation the rights to use, copy, modify, merge, publish, distribute, 
sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is 
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies 
or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, 
INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR 
PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS 
BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, 
TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE 
OR OTHER DEALINGS IN THE SOFTWARE.

Reference: http://opensource.org.
'''

# global logger, shared with germline.py (same name, see LOGGER_NAME there) -- 2026-11-09
# All messages go through this logger, to the screen (the SLURM .out file) and to the log file; DEBUG messages
# only with --debug (see setup_logger()) -- 2026-12-07
logger = logging.getLogger(LOGGER_NAME)
logger.setLevel(logging.INFO)
if not logger.handlers:
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter(
        '[{asctime}] {levelname:8s} {filename} {message}', style='{'))
    logger.addHandler(handler)

# Function to optionally add file logging
def setup_logger(logfile_path, level=logging.INFO):
    """
    Add file logging to the shared logger and set its level. Safe to call more than once, e.g. as the
    initializer of worker processes: a log file that is already attached is not attached again.
    Args:
        logfile_path (str): Path to the log file.
        level (int): Logging level: logging.INFO, or logging.DEBUG with --debug.
    """

    logger.setLevel(level)
    logfile_path = os.path.abspath(logfile_path)
    if any(isinstance(h, logging.FileHandler) and h.baseFilename == logfile_path for h in logger.handlers):
        return
    handler = logging.FileHandler(logfile_path)
    handler.setFormatter(logging.Formatter('[{asctime}] {levelname:8s} {filename} {message}', style='{'))
    logger.addHandler(handler)

def default_logfile(args):
    """
    Return the default log file: OUT/logs/MonopogenLite.<subcommand>[.<chromosome>].<YYYYMMDD-HHMMSS>.log.
    Every run gets its own log file: the 23 germline array tasks of a study share one --out folder, and
    previously all wrote to the same OUT/MonopogenLite.YYYYMMDD.log -- 2026-12-07
    Args:
        args (argparse.Namespace): Parsed command-line arguments.
    """
    parts = ["MonopogenLite", args.subcommand]
    if getattr(args, "chromosome", None):
        chromosome = normalize_chromosome(args.chromosome)
        # An unsupported --chromosome is reported by germline(); keep only safe characters for the file name here.
        parts.append(f"chr{chromosome}" if chromosome else "".join(c for c in str(args.chromosome) if c.isalnum()))
    parts.append(datetime.now().strftime("%Y%m%d-%H%M%S"))
    return str(Path(args.out).resolve() / "logs" / (".".join(parts) + ".log"))

def slurm_memory_gb():
    """Return the memory of this SLURM job in GB (from SLURM_MEM_PER_NODE, or SLURM_MEM_PER_CPU x CPUs), or None outside SLURM."""
    per_node = os.environ.get("SLURM_MEM_PER_NODE")
    per_cpu = os.environ.get("SLURM_MEM_PER_CPU")
    cpus = os.environ.get("SLURM_CPUS_PER_TASK") or os.environ.get("SLURM_CPUS_ON_NODE")
    try:
        if per_node:
            return int(per_node) / 1024
        if per_cpu and cpus:
            return int(per_cpu) * int(cpus) / 1024
    except ValueError:
        return None
    return None

def plan_beagle_memory(args, n_jobs, beagle_threads):
    """
    Decide how many region jobs run at once and how much Java heap (-Xmx, GB) each Beagle run gets -- 2026-12-07
    Previously every Beagle run got -Xmx20g, so two region jobs at once asked for 40 GB in a 32 GB SLURM job.
    - The threads allow nthreads // beagle_threads jobs at once (at most the number of jobs).
    - Inside SLURM, 80% of the job's memory is shared out (the rest is for Java overhead and bcftools):
      without --beagle-mem every parallel job gets an equal share; with --beagle-mem, fewer jobs run at once
      if needed, and the run stops if even one Beagle run does not fit.
    - Outside SLURM, every Beagle run gets --beagle-mem, or 20 GB as before.
    Args:
        args (argparse.Namespace): Parsed command-line arguments (nthreads, beagle_mem).
        n_jobs (int): Number of region jobs.
        beagle_threads (int): Number of threads per Beagle run.
    Returns:
        tuple: (number of jobs at once, GB per Beagle run).
    """
    parallel = max(1, min(n_jobs, args.nthreads // beagle_threads))
    available = slurm_memory_gb()
    if available is None:
        beagle_mem = args.beagle_mem or 20
        logger.info(f"Not running in a SLURM job; each Beagle run gets {beagle_mem} GB, {parallel} job(s) at once.")
        return parallel, beagle_mem
    usable = int(available * 0.8)
    if args.beagle_mem:
        beagle_mem = args.beagle_mem
        if beagle_mem > usable:
            fail(f"--beagle-mem {beagle_mem} GB does not fit in this SLURM job: it has {available:.0f} GB, of which "
                 f"{usable} GB can go to Beagle. Lower --beagle-mem or ask SLURM for more memory (--mem).")
        parallel = max(1, min(parallel, usable // beagle_mem))
    else:
        beagle_mem = max(1, usable // parallel)
    logger.info(f"SLURM job memory: {available:.0f} GB; {parallel} region job(s) at once, each Beagle run gets {beagle_mem} GB.")
    if beagle_mem < 8:
        logger.warning(f"Beagle gets only {beagle_mem} GB per run; if Beagle runs out of memory, ask SLURM for more "
                       f"memory (--mem) or lower --nthreads so fewer jobs run at once.")
    return parallel, beagle_mem

def log_settings(args, beagle_threads, parallel, beagle_mem):
    """
    Log the germline settings in effect.
    Args:
        args (argparse.Namespace): Parsed command-line arguments.
        beagle_threads (int): Number of threads per Beagle run.
        parallel (int): Number of region jobs run at once.
        beagle_mem (int): GB of Java heap per Beagle run.
    """
    logger.info("Settings:")
    logger.info(f"  - App path...............: {args.app_path}")
    logger.info(f"  - Threads................: {args.nthreads} (Beagle threads per job: {beagle_threads})")
    logger.info(f"  - Jobs at once...........: {parallel} (Beagle memory per job: {beagle_mem} GB)")
    logger.info(f"  - Debug mode.............: {args.debug}")
    logger.info(f"  - Verbosity..............: {args.verbose}")
    logger.info(f"  - Output.................: {args.out}")
    logger.info(f"  - Regions................: {args.region}")
    logger.info(f"  - Reference..............: {args.reference}")
    logger.info(f"  - Imputation panel.......: {args.imputation_panel}")

def run_job(job):
    """
    Run one germline job script, with its output (Beagle progress, the 'skipping Beagle' message, start and
    end times) written to its own job log. The main log gets one line when the job starts and one when it
    ends, with the duration; for a failed job also the last 20 lines of the job log -- 2026-12-07
    Previously runCMD() ran the script through the shell and discarded its output unless it failed.
    Args:
        job (dict): 'jobid', 'script' (path to the job script) and 'log' (path to the job log).
    Returns:
        bool: True if the job succeeded.
    """
    Path(job["log"]).parent.mkdir(parents=True, exist_ok=True)
    logger.info(f"Job {job['jobid']} started; job log: [{job['log']}].")
    start = datetime.now()
    with open(job["log"], "w") as job_log:
        result = subprocess.run(["bash", job["script"]], stdout=job_log, stderr=subprocess.STDOUT)
    duration = str(datetime.now() - start).split(".")[0]
    if result.returncode == 0:
        logger.info(f"Job {job['jobid']} finished in {duration}.")
        return True
    with open(job["log"]) as job_log:
        last_lines = "".join(job_log.readlines()[-20:])
    logger.error(f"Job {job['jobid']} FAILED after {duration} (exit code {result.returncode}). "
                 f"Last lines of [{job['log']}]:\n{last_lines}")
    return False

# Disabled -- 2026-12-07: unused; failed germline jobs are reported in germline() instead. Kept as comments while testing.
# # Function to print errors if any exist -- 2024-08-08
# def error_check(all, output, step):
#     """
#     Check if all expected jobs have been completed successfully.
#     Args:
#         all (list): List of all expected job IDs.
#         output (list): List of completed job IDs.
#         step (str): The step of the pipeline being checked.
#     """
#
#     job_fail = 0
#     for id in all:
#         if id not in output:
#             logger.error("In "+ step + " step " + id + " failed!")
#             job_fail = job_fail + 1
#
#     if job_fail > 0:
#         logger.error("Failed! See instructions above.")
#         sys.exit(1)

# Tools needed per subcommand -- 2026-12-07
# preProcess filters BAMs with pysam and indexes them with samtools; germline calls variants with bcftools
# and phases them with Beagle (java + beagle.jar). vcftools and bgzip were checked before, but are never used.
REQUIRED_TOOLS = {
    "preProcess": ["samtools"],
    "germline": ["bcftools", "java"],
}

# SHA-256 of beagle.27Jan18.7e1.jar (Beagle 4.1), the jar in apps/ (also in apps/beagle.jar.sha256) -- 2026-12-07
# Source: https://faculty.washington.edu/browning/beagle/beagle.27Jan18.7e1.jar (see apps/README.md).
BEAGLE_SHA256 = "6c94610b278fc108c3e80b1134226911be1fc92b7d378ba648ac3eb97c5a3207"

def file_sha256(path):
    """Return the SHA-256 checksum of a file."""
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()

def tool_version(cmd):
    """Return the first line of a tool's version output (java and Beagle write it to stderr), or '' if there is none."""
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired) as e:
        return f"unknown ({e})"
    output = (result.stdout.strip() or result.stderr.strip()).split("\n")
    return output[0] if output else ""

def find_tools(args):
    """
    Find the tools the subcommand needs on PATH (and beagle.jar in --app-path for germline), set the global tool
    paths used to build the commands, and log their locations and versions. Stops with one error message listing
    everything that is missing. Replaces the separate checks in main() (which printed an error for a missing tool
    and carried on, so the run crashed later) and check_dependencies() in germline.py -- 2026-12-07
    Args:
        args (argparse.Namespace): Parsed command-line arguments.
    """
    global samtools, bcftools, java, beagle
    samtools = bcftools = java = beagle = None
    logger.info("Checking the existence of the necessary tools.")
    found, missing = {}, []
    for tool in REQUIRED_TOOLS[args.subcommand]:
        location = shutil.which(tool)
        if location is None:
            missing.append(f"[{tool}] is not on PATH")
        else:
            found[tool] = os.path.abspath(location)
    if args.subcommand == "germline":
        jar = Path(args.app_path).resolve() / "beagle.jar"
        if jar.is_file():
            found["beagle"] = str(jar)
        else:
            missing.append(f"[beagle.jar] is not in --app-path [{args.app_path}]")
    if missing:
        fail("Missing tool(s): " + "; ".join(missing) + ". Is the 'monopogen' environment activated?")

    samtools = found.get("samtools")
    bcftools = found.get("bcftools")
    java = found.get("java")
    beagle = found.get("beagle")
    version_cmds = {"samtools": [samtools, "--version"], "bcftools": [bcftools, "--version"],
                    "java": [java, "-version"], "beagle": [java, "-jar", beagle] if beagle else None}
    for tool, location in found.items():
        logger.info(f"  - {tool}: {location} ({tool_version(version_cmds[tool])})")
    # Check that beagle.jar is the Beagle 4.1 jar MonopogenLite was tested with -- 2026-12-07
    if beagle:
        checksum = file_sha256(beagle)
        if checksum == BEAGLE_SHA256:
            logger.info("  - beagle.jar checksum matches beagle.27Jan18.7e1.jar (Beagle 4.1).")
        else:
            logger.warning(f"beagle.jar [{beagle}] is not beagle.27Jan18.7e1.jar (Beagle 4.1), which MonopogenLite was "
                           f"tested with: its SHA-256 is {checksum}, expected {BEAGLE_SHA256}. MonopogenLite needs Beagle 4.1 "
                           f"(newer versions have no gl= option); see apps/README.md.")

# Disabled -- 2026-12-07: replaced by find_tools(), which logs every tool's location and version. Kept as comments while testing.
# # Utility function to log tool versions -- 2024-06-05
# def log_tool_versions(logger, args):
#     """
#     Log the versions of essential tools used in the pipeline.
#     Args:
#         logger (logging.Logger): Logger instance to log the tool versions.
#         args (argparse.Namespace): Parsed command-line arguments; app_path locates beagle.jar.
#     """
#
#     # args is passed in; there is no global 'args', so the Beagle version was never logged before -- 2026-11-09
#     app_path = getattr(args, "app_path", None)
#     tools = {
#         "bcftools": ["bcftools", "--version"],
#     }
#     if app_path:
#         tools["beagle"] = ["java", "-jar", str(Path(app_path) / "beagle.jar")]
#     for name, cmd in tools.items():
#         try:
#             result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
#             version_info = result.stdout.strip().split('\n')[0] or result.stderr.strip().split('\n')[0]
#             logger.info(f"{name} version: {version_info}")
#         except Exception as e:
#             logger.warning(f"Failed to retrieve version for {name}: {e}")

# Disabled -- 2026-11-09: unused (per-sample jobs were replaced by per-chromosome jobs) and broken: it called generate_bcftools_command() and generate_beagle_cmd_gt() with the wrong arguments. Kept as comments while testing.
# # Function to build sample commands for variant calling and phasing
# def build_sample_commands(samples, chrom, out_path, args):
#     commands = []
#     for sample in samples:
#         bam_path = sample["bam"]
#         sampleID = sample["sampleID"]
#         output_vcf = out_path / "VCF" / f"{sampleID}.chr{chrom}.bcf"
#         # Updated: pass bam_path, chrom, args.reference, out_path
#         bcftools_cmd = generate_bcftools_command(bam_path, chrom, args.reference, out_path)
#         # bcftools_cmd = generate_bcftools_command(bam_path, sampleID, chrom, out_path)
#         if hasattr(args, 'impute') and args.impute:
#             if hasattr(args, 'genotype') and args.genotype:
#                 beagle_cmd = generate_beagle_cmd_gt(output_vcf, args.app_path, out_path)
#             else:
#                 beagle_cmd = generate_beagle_cmd_gp(output_vcf, args.app_path, out_path)
#             command = f"{bcftools_cmd} && {beagle_cmd}"
#         else:
#             command = bcftools_cmd
#         commands.append((sampleID, command))
#     return commands

# Quoting and file names -- 2026-12-07
# Every path and region in the generated commands is quoted with shlex.quote(), so paths with spaces or shell
# characters cannot break or change the commands. A region is written 'chr1:1-50000' in bcftools commands and logs,
# and 'chr1_1-50000' in file names (region_file_tag()), because colons in file names cause trouble in some tools.
# A whole chromosome keeps its name, e.g. monopogen_chr1_sorted.vcf.gz.
q = shlex.quote

def region_file_tag(region):
    """
    Return the region as used in file names: 'chr1' stays 'chr1', 'chr1:1-50000' becomes 'chr1_1-50000'.
    Args:
        region (str): Region as returned by read_regions_for_chromosome().
    """
    return region.replace(":", "_")

def region_vcf(out, region, suffix=".vcf.gz"):
    """Return the path of a germline output file of a region, e.g. OUT/monopogen_chr1_1-50000.vcf.gz."""
    return f"{out}/monopogen_{region_file_tag(region)}{suffix}"

# Function to write a job script for germline variant calling
def write_job_script(region, command, out_path, version=VERSION, verbose=False):
    tag = region_file_tag(region)
    script_path = out_path / f"runGermline_{tag}.sh"
    vcf_file_name = f"{out_path}/monopogen_{tag}"
    vcf_extension = ".vcf.gz"
    # pipefail and '|| exit 1' make the script exit with an error when any step fails, so the failure is
    # reported instead of the script ending successfully; sorting/indexing is part of the command -- 2026-11-09
    # The header names MonopogenLite (not germline.py), and records when and with which command line the
    # script was created, so a job script can be traced back to its run -- 2026-12-07
    label = f"[MonopogenLite v{version} germline]"
    created = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    command_line = shlex.join(sys.argv).replace("\n", " ")
    slurm_script_content = f"""#!/bin/bash
# {VERSION_NAME} v{version} -- germline job for {region}
# Created: {created}
# Command: {command_line}
echo "{label} Start time: $(date)"
echo "{label} Running job: {region}"

source ~/.bashrc
micromamba activate monopogen
set -o pipefail

{command} || {{ echo "{label} Job {region} FAILED: $(date)"; exit 1; }}

#rm {q(vcf_file_name + vcf_extension)} {q(vcf_file_name + ".gp" + vcf_extension)} {q(vcf_file_name + ".phased" + vcf_extension)}

echo "{label} End time: $(date)"
"""
    write_slurm_script(script_path, slurm_script_content, verbose=verbose)
    return str(script_path)

# Helper function to write SLURM (shell) scripts
def write_slurm_script(path, content, verbose=False):
    """
    Write a SLURM script to the specified path.
    Args:
        path (str or Path): The path where the script will be written.
        content (str): The content of the SLURM script.
        verbose (bool): If True, print a message indicating the script was written.
    """

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as f:
        f.write(content)
    # Make the script executable; os.chmod instead of os.system('chmod +x ...') -- 2026-12-07
    os.chmod(path, os.stat(path).st_mode | 0o111)
    if verbose:
        logger.info(f"  - SLURM script written to: {path}")

# Function to generate bcftools command for mpileup and filtering
def generate_bcftools_command(bam_filter, region, reference, out):
    """
    Generate the bcftools command for mpileup and filtering.
    Args:
        bam_filter (str): Path to the list of BAM files.
        region (str): Region to process: 'chrN' (whole chromosome) or 'chrN:start-end'.
        reference (str): Path to the reference genome FASTA file.
        out (str): Output directory where the VCF file will be saved.
    """
    # mpileup only computes the genotype likelihoods (PL); bcftools call computes the genotypes from them.
    # --skip-any-set spells out mpileup's default (unmapped, secondary, QC-failed and duplicate reads are not used);
    # preProcess already removes these reads, see BamFilter() -- 2026-12-07
    bcf = q(bcftools)
    return (
        f"{bcf} mpileup -b {q(str(bam_filter))} --fasta-ref {q(reference)} --regions {q(region)} --skip-any-set UNMAP,SECONDARY,QCFAIL,DUP --min-MQ 20 --min-BQ 20 --annotate FORMAT/DP "
        f"| {bcf} call -mv -Ou "
        f"| {bcf} norm -m-both --rm-dup both --check-ref wx --fasta-ref {q(reference)} "
        f"| {bcf} annotate --set-id '%CHROM:%POS:%REF:%ALT' "
        f"| {bcf} filter --exclude 'ALT !~ \"^[ATGC]$\"' "
        f"| {bcf} +fill-tags -Oz -o {q(region_vcf(out, region))}")

# Function to generate Beagle command for genotype probabilities
# The gl= input and out= paths were corrected on 2026-01-24 (Damian), so the phasing step reads the output of this step.
def generate_beagle_cmd_gp(region, out, imputation_vcf, chrom, beagle_threads, beagle_mem=20):
    """
    Generate the Beagle command for genotype probabilities.
    Args:
        region (str): Region to process: 'chrN' or 'chrN:start-end'.
        out (str): Output directory where the genotype probabilities will be saved.
        imputation_vcf (str): Path to the imputation panel VCF file.
        chrom (str): Chromosome to process (no longer used: Beagle gets the region itself, see below).
        beagle_threads (int): Number of threads Beagle uses.
        beagle_mem (int): Java heap for Beagle in GB (-Xmx), see plan_beagle_memory().
    """
    # Beagle reads only the region from the panel (chrom=chr1:1-50000 instead of chrom=chr1), instead of the whole
    # chromosome for every region job. A whole-chromosome region stays chrom=chr1. No margin around the region is
    # needed: with impute=false Beagle only uses the markers of the input VCF, and bcftools called those in the
    # region only -- 2026-12-07

    return (
        f"{q(java)} -Xmx{beagle_mem}g -jar {q(beagle)} {q('gl=' + region_vcf(out, region))} {q(f'ref={imputation_vcf}')} "
        f"{q(f'chrom={region}')} {q('out=' + region_vcf(out, region, '.gp'))} impute=false modelscale=2 "
        f"nthreads={beagle_threads} gprobs=true niterations=0"
    )

# Function to generate Beagle command for genotype phasing
# The gt= input and out= paths were corrected on 2026-01-24 (Damian): gt= is the .gp.vcf.gz written by generate_beagle_cmd_gp().
def generate_beagle_cmd_gt(region, out, imputation_vcf, chrom, beagle_threads, beagle_mem=20):
    """
    Generate the Beagle command for genotype phasing.
    Args:
        region (str): Region to process: 'chrN' or 'chrN:start-end'.
        out (str): Output directory where the phased genotypes will be saved.
        imputation_vcf (str): Path to the imputation panel VCF file.
        chrom (str): Chromosome to process (no longer used: Beagle gets the region itself, see below).
        beagle_threads (int): Number of threads Beagle uses.
        beagle_mem (int): Java heap for Beagle in GB (-Xmx), see plan_beagle_memory().
    """
    # Beagle reads only the region from the panel (chrom=chr1:1-50000 instead of chrom=chr1), instead of the whole
    # chromosome for every region job. A whole-chromosome region stays chrom=chr1. No margin around the region is
    # needed: with impute=false Beagle only uses the markers of the input VCF, and bcftools called those in the
    # region only -- 2026-12-07

    return (
        f"{q(java)} -Xmx{beagle_mem}g -jar {q(beagle)} {q('gt=' + region_vcf(out, region, '.gp.vcf.gz'))} {q(f'ref={imputation_vcf}')} "
        f"{q(f'chrom={region}')} {q('out=' + region_vcf(out, region, '.phased'))} impute=false modelscale=2 "
        f"nthreads={beagle_threads} gprobs=true niterations=0"
    )

# Disabled -- 2026-12-07: unused; it only created the empty preprocess/ and scripts/ folders that nothing uses.
# Kept as comments while testing.
# # Function to make output directories
# def prepare_output_dirs(base_out, subdirs, verbose=False):
#     """
#     Create output directories if they do not exist.
#     Args:
#         base_out (str or Path): Base output directory where subdirectories will be created.
#         subdirs (list): List of subdirectory names to create.
#         verbose (bool): If True, print messages about created directories.
#     """
#     base_out = Path(base_out)
#     base_out.mkdir(parents=True, exist_ok=True)
#     for subdir in subdirs:
#         path = base_out / subdir
#         path.mkdir(parents=True, exist_ok=True)
#         if verbose:
#             logger.info(f"  - Created directory: {path}")

# Disabled -- 2026-11-09: unused; germline now builds the per-chromosome BAM lists with build_chromosome_bam_list(). Kept as comments while testing.
# # Function to read a sample list based on the region file and return a list of dicts with a "bam" key
# def read_sample_list_file(region_file_path, out):
#     """
#     Read the sample list based on the region file.
#
#     Args:
#         region_file_path (str): Path to the region file.
#         out (str): Output directory.
#
#     Returns:
#         list of dict: A list of samples where each sample is a dictionary with at least a 'bam' key.
#     """
#     sample_set = set()
#     with open(region_file_path) as f:
#         for line in f:
#             parts = line.strip().split(",")
#             if len(parts) >= 1:
#                 chrom = parts[0]
#                 # FIXME: Adjust the file path to the correct folder with the lists containing the BAMS per chromosome.
#                 bam_file_path = Path(out) / ".." / "ListedBamsPerChr" / f"{chrom}.lst"
#                 print(
#                     f"  -- DEBUGGING: The BAM file path is: [{bam_file_path}].")
#                 with bam_file_path.open() as bf:
#                     for line in bf:
#                         bam = line.strip()
#                         sample_set.add(bam)
#
#     samples = [{"bam": bam} for bam in sorted(sample_set)]
#     return samples

# Sample IDs: letters, digits, '.', '_' and '-', not starting with '.' or '-' -- 2026-12-07
SAMPLE_ID_PATTERN = re.compile(r"[A-Za-z0-9_][A-Za-z0-9._-]*")

# Chromosomes MonopogenLite can call; the imputation panel covers 1-22 and X -- 2026-11-09
SUPPORTED_CHROMOSOMES = [str(n) for n in range(1, 23)] + ["X"]

def normalize_chromosome(name):
    """
    Return the chromosome as '1'-'22' or 'X' (without 'chr'), or None if it is not supported.
    Args:
        name (str or int): Chromosome, e.g. 1, '1', 'chr1', 'X', 'chrX'.
    """
    bare = str(name).strip()
    if bare.lower().startswith("chr"):
        bare = bare[3:]
    bare = bare.upper()
    return bare if bare in SUPPORTED_CHROMOSOMES else None

def read_regions_for_chromosome(region_file, chromosome):
    """
    Return the regions of one chromosome in the region file, as 'chrN' or 'chrN:start-end'.
    Lines are 'chromosome' or 'chromosome,start,end'; blank lines and lines starting with '#' are skipped.
    Every line of the file is checked, not only those of this chromosome, so a mistake is found by the first
    task instead of only by the task of that chromosome. This is the only check of the region file; the separate
    check in validate_user_setting_germline() is disabled -- 2026-12-07
    Args:
        region_file (str): Path to the region file.
        chromosome (str): Chromosome as returned by normalize_chromosome().
    """
    regions = []
    unsupported = set()
    with open(region_file) as f_in:
        for line_number, line in enumerate(f_in, start=1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            record = [field.strip() for field in line.split(",")]
            if len(record) not in (1, 3):
                fail(f"Line {line_number} of the region file [{region_file}] should have 1 column (chromosome) "
                      f"or 3 comma-delimited columns (chromosome,start,end): [{line}].")
            # Start and end must be whole numbers with 1 <= start <= end; they end up in the job commands -- 2026-12-07
            if len(record) == 3:
                start, end = record[1], record[2]
                if not (start.isdigit() and end.isdigit()) or int(start) < 1 or int(start) > int(end):
                    fail(f"Line {line_number} of the region file [{region_file}]: start and end must be whole numbers "
                         f"with 1 <= start <= end: [{line}].")
            line_chromosome = normalize_chromosome(record[0])
            if line_chromosome is None:
                unsupported.add(record[0])
                continue
            if line_chromosome != chromosome:
                continue
            if len(record) == 1:
                region = f"chr{chromosome}"
            else:
                region = f"chr{chromosome}:{int(record[1])}-{int(record[2])}"
            # The same region twice would write the same files twice -- 2026-12-07
            if region in regions:
                fail(f"Line {line_number} of the region file [{region_file}] repeats the region {region}.")
            regions.append(region)
    if unsupported:
        logger.warning(f"The region file [{region_file}] has lines for chromosome(s) MonopogenLite does not call "
                       f"(only 1-22 and X); these lines are ignored: {', '.join(sorted(unsupported))}.")
    if f"chr{chromosome}" in regions and len(regions) > 1:
        logger.warning(f"The region file [{region_file}] lists the whole chr{chromosome} and also parts of it; "
                       f"these overlap, so variants in the parts are called twice.")
    return regions

def build_chromosome_bam_list(out, preprocess_dir, chrom_label):
    """
    Return the path to OUT/ListedBamsPerChr/<chrom_label>.lst and the number of BAMs in it.
    If the list does not exist, it is built from the preProcess output: every
    <preprocess_dir>/*/Bam/*_<chrom_label>.filter.bam. Every listed BAM must exist and be indexed.
    Args:
        out (str or Path): Output directory of germline.
        preprocess_dir (str or Path): Directory holding one preProcess output folder per sample.
        chrom_label (str): Chromosome with 'chr' prefix, e.g. 'chr1'.
    """
    list_path = Path(out) / "ListedBamsPerChr" / f"{chrom_label}.lst"
    found = sorted(str(p) for p in Path(preprocess_dir).glob(f"*/Bam/*_{chrom_label}.filter.bam"))
    if list_path.is_file():
        listed = [line.strip() for line in list_path.open() if line.strip()]
        logger.info(f"Using the existing BAM list [{list_path}] with {len(listed)} BAM(s).")
        if sorted(listed) != found:
            logger.warning(f"The existing BAM list [{list_path}] differs from the {len(found)} filtered BAM(s) found in "
                           f"[{preprocess_dir}/*/Bam/]. Delete the list to let germline rebuild it.")
    else:
        if not found:
            fail(f"No filtered BAM files (*_{chrom_label}.filter.bam) found in [{preprocess_dir}/*/Bam/]. "
                  f"Run preProcess first, or set --preprocess-dir.")
        list_path.parent.mkdir(parents=True, exist_ok=True)
        tmp_path = list_path.with_name(list_path.name + ".tmp")
        tmp_path.write_text("\n".join(found) + "\n")
        os.replace(tmp_path, list_path)
        listed = found
        logger.info(f"Wrote the BAM list [{list_path}] with {len(found)} BAM(s) found in [{preprocess_dir}/*/Bam/].")
    missing = [bam for bam in listed if not Path(bam).is_file() or not Path(bam + ".bai").is_file()]
    if missing:
        fail(f"{len(missing)} BAM(s) in [{list_path}] are missing or not indexed, e.g. {missing[:3]}.")
    return list_path, len(listed)

# Function to perform germline variant calling -- 2024-08-08
def germline(args):
    """
    Perform germline variant calling and phasing from single-cell sequencing data.
    Args:
        args (argparse.Namespace): Parsed command-line arguments.
    """

    logger.info("Performing germline variant calling with the following arguments.")
    if args.debug:
        logger.debug(f"Germline before print_parameters_given()")
    print_parameters_given(args)

    logger.info("Checking existence of essential resource files.")
    if args.debug:
        logger.debug(f"Germline before validate_user_setting()")
    validate_user_setting_germline(args)

    # Tools (and beagle.jar) were checked in main() by find_tools() -- 2026-12-07

    # Create necessary directories -- 2024-09-17
    if not args.out:
        fail(f"Output directory not specified!")
    # No longer neccessary for per region variant calling.
    #prepare_output_dirs(args.out, ['germline', 'scripts'], verbose=args.verbose)
    out_path = Path(args.out)

    # Load samples from the region file (NOT RELEVANT FOR REGION SPECIFIC VARIANT CALLING)
    #samples = read_sample_list_file(region_file_path=args.region, out=args.out)
    # Convert to expected sample dict format
    #samples = [{"sampleID": Path(bam["bam"]).stem.replace(".filter", "").replace(".bam", ""), "bam": bam["bam"]} for bam in samples]
    #if args.debug:
        #logger.debug(f"Sample list loaded with {len(samples)} samples.")
        #logger.debug(f"Sample list: {samples}")

    # Select the regions of this chromosome from the region file -- 2026-11-09
    # Regions are matched on chromosome name instead of line number, so the region file may list the
    # chromosomes in any order, with or without the 'chr' prefix, and may hold several start-end regions
    # per chromosome (one job each).
    chromosome = normalize_chromosome(args.chromosome)
    if chromosome is None:
        fail(f"--chromosome '{args.chromosome}' is not supported; use 1-22 or X, with or without 'chr'.")
    chrom_label = f"chr{chromosome}"
    if args.verbose:
        logger.info(f"  - Checking the region file [{args.region}] for {chrom_label}.")
    regions = read_regions_for_chromosome(args.region, chromosome)
    if not regions:
        fail(f"The region file [{args.region}] has no line for {chrom_label}.")
    logger.info(f"Found {len(regions)} region(s) for {chrom_label}: {', '.join(regions)}.")

    # List of filtered BAMs (one per sample) for this chromosome, built from the preProcess output -- 2026-11-09
    preprocess_dir = args.preprocess_dir or args.out
    bam_filter, N_sample = build_chromosome_bam_list(out_path, preprocess_dir, chrom_label)
    if args.verbose:
        logger.info(f"  - {N_sample} sample BAM(s) listed in [{bam_filter}].")

    # check the imputation panel file
    if args.verbose:
        logger.info(f"  - Checking the imputation panel file: [{args.imputation_panel}].")
    imputation_vcf = Path(args.imputation_panel) / f"1kGP_high_coverage_Illumina.SNVonly_poly.filtered_AF_5e-04.norm.fixvariantid.{chrom_label}.vcf.gz"
    if not imputation_vcf.is_file():
        fail(f"The imputation panel file [{imputation_vcf}] cannot be found!")

    # Beagle gets half of the threads, but at least one -- 2026-11-09
    # Renamed from nthreads_downsample: it is the number of Beagle threads, nothing is downsampled -- 2026-12-07
    beagle_threads = max(1, args.nthreads // 2)
    if args.debug:
        logger.debug(f"number of threads used: {args.nthreads}; Beagle uses {beagle_threads}.")
    # How many region jobs run at once, and the Java heap per Beagle run, within the SLURM job's memory -- 2026-12-07
    parallel, beagle_mem = plan_beagle_memory(args, len(regions), beagle_threads)

    joblst = []
    for jobid in regions:
        if args.verbose:
            logger.info(f"  - Starting germline variant calling for region {jobid}.")

        # Germline variant calling with bcftools (see generate_bcftools_command())
        # https://samtools.github.io/bcftools/bcftools.html
        # https://www.biostars.org/p/425139/
        # https://www.biostars.org/p/418738/
        # mpileup a single region
        # -b list of input BAM files
        # --regions region to include
        # --min-MQ Minimum mapping quality for an alignment to be used [0]
        # --min-BQ Minimum base quality for a base to be considered [13]
        # --annotate FORMAT/DP
        # norm -m-both --rm-dup both > split multi-allelics, both INDEL and SNP, into bi-allelic, but remove duplicate alleles based on chrom, pos, ref, alt
        # --check-ref wx -f > check reference allele (-w warn only; -x fix issues) and use reference data (-f)
        # what to do when incorrect or missing REF allele is encountered:
        # exit (e), warn (w), exclude (x), or set/fix (s) bad sites.
        # The w option can be combined with x and s.
        # Note that s can swap alleles and will update genotypes (GT) and AC counts,
        # but will not attempt to fix PL or other fields.
        # Also note, and this cannot be stressed enough,
        # that s will NOT fix strand issues in your VCF, do NOT use it for that purpose!!!
        # (Instead see http://samtools.github.io/bcftools/howtos/plugin.af-dist.html and <https://samtools.github.io/bcftools/howtos/plugin.fixref.html>.)
        # annotate --set-id '%CHROM:%POS:%REF:%ALT' > set ID to CHROM:POS:REF:ALT
        # filter -e \'ALT !~ "^[ATGC]$"\ > to remove non-ATGC bases
        # +fill-tags -Oz > fill tag (the INFO field) and compress output

        # the full command
        # bcftools mpileup -b /path/to/MonopogenLite/example/Bam/chr22.filter.bam.lst --check-ref wx --fasta-ref /path/to/references/fasta/hg38.fa --regions chr22 --min-MQ 20 --min-BQ 20 --annotate FORMAT/DP
        # | bcftools norm -m-both --rm-dup both --check-ref wx --fasta-ref /path/to/references/fasta/hg38.fa
        # | bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT'
        # | bcftools filter --exclude 'ALT !~ "^[ATCG]$"'
        # | bcftools +fill-tags -Oz -o /path/to/MonopogenLite/example/germline_test/chr22.gl.vcf.gz
        cmd1 = generate_bcftools_command(bam_filter, jobid, args.reference, str(out_path))

        if args.verbose:
            logger.info(f"    * germline variant calling")
        if args.debug:
            logger.debug(f"Command to run: {cmd1}")

        # germline variant phasing of genotype probabilities
        cmd3 = generate_beagle_cmd_gp(jobid, str(out_path), imputation_vcf, chrom_label, beagle_threads, beagle_mem)

        if args.verbose:
            logger.info(f"    * germline variant phasing of genotype probabilities")
        if args.debug:
            logger.debug(f"Command to run: {cmd3}")

        # germline variant phasing of genotypes
        # cmd5 = java + " -Xmx20g -jar " + beagle +  " gt=" +  out + "/germline/" +  jobid + ".germline.vcf"  +  " ref=" +  imputation_vcf  +  "  chrom=" + record[0]  + " out="   +  out + "/germline/" + jobid+ ".phased " + "impute=false modelscale=2 nthreads=" + nthreads_downsample + " gprobs=true niterations=0"
        # cmd5 = cmd5 + "\n" + "rm -v " +  out + "/germline/" +  jobid + ".germline.vcf"
        cmd5 = generate_beagle_cmd_gt(jobid, str(out_path), imputation_vcf, chrom_label, beagle_threads, beagle_mem)

        if args.verbose:
            logger.info(f"    * germline variant phasing of genotypes")
        if args.debug:
            logger.debug(f"Command to run: {cmd5}")

        # OBSOLETE code -- 2024-09-17
        # The genotype field typically indicates whether a variant is present in an individual. For example:
        # - 0/0 means the individual is homozygous for the reference allele (no variation).
        # - 0/1 means the individual is heterozygous, carrying one reference allele and one alternate allele.
        # - 1/1 means the individual is homozygous for the alternate allele.
        # Filtering out 0/0 calls means you are removing positions where the individual has
        # the reference allele on both chromosomes and no variant.
        # To increase computational efficiency, we could filter out 0/0 calls from the VCF file
        # when it concerns one sample. However, it is not useful in all cases. For instance,
        # when you are working with multiple samples, you might want to keep the 0/0 calls
        # to identify the reference allele frequency and to perform population genetics analyses.
        # The following command filters out 0/0 calls from the VCF file when it concerns one sample
        # and writes the output to a new VCF file conditional on a flag -z, --homozygote-filter.
        # However, after careful consideration this has changed to always keep the 0/0 calls.
        # If not, we artificially create missing data, where there is none. It is better
        # to filter 0/0 calls later prior to downstream genetic analyses.
        # if N_sample == 1:
        # 	if args.homozygote_filter:
        # 		cmd4 = "zless -S " +  out + "/germline/" + jobid + ".gp.vcf.gz | grep -v  0/0  > " +  out + "/germline/" + jobid + ".germline.vcf"
        # elif N_sample > 1:
        # 	cmd4 = "zless -S " +  out + "/germline/" + jobid + ".gp.vcf.gz   > " +  out + "/germline/" + jobid + ".germline.vcf"
        # f_out.write(cmd4 + "\n")

        # Disabled: this created one job per sample instead of one per region.
        # commands = build_sample_commands(samples, record[0], out_path, args)
        # for jobid, (_, command) in enumerate(commands):
        # 	write_job_script(jobid, command, out_path, version=VERSION, verbose=args.verbose)
        # for jobid, (_, command) in enumerate(commands):
        # 	script_path = write_job_script(jobid, command, out_path, version=VERSION, verbose=args.verbose)
        # 	joblst.append(f'bash "{script_path}"')

        # Compose the steps requested with --step; one job per region -- 2026-11-09
        # The unphased VCF is sorted and indexed right after calling, so it is kept even if phasing fails.
        # File names use the region's file tag (chr1_1-50000), see region_file_tag(); paths are quoted -- 2026-12-07
        unphased_vcf = region_vcf(out_path, jobid)
        sorted_vcf = region_vcf(out_path, jobid, "_sorted.vcf.gz")
        cmd_sort = f"{q(bcftools)} sort {q(unphased_vcf)} -Oz -o {q(sorted_vcf)} && {q(bcftools)} index -t {q(sorted_vcf)}"

        # Beagle stops with an error on a VCF without variants; skip phasing for such a region instead of failing the job.
        def unless_no_variants(cmd):
            return (f'if [ -z "$({q(bcftools)} view -H {q(unphased_vcf)} | head -n 1)" ]; '
                    f'then echo "No variants called in {jobid}; skipping Beagle."; else {cmd}; fi')

        step_commands = {
            "varScan": [cmd1, cmd_sort],
            "varProb": [unless_no_variants(cmd3)],
            "varPhasing": [cmd5],
            "all": [cmd1, cmd_sort, unless_no_variants(f"{cmd3} && {cmd5}")],
        }
        required_input = {"varProb": unphased_vcf,
                          "varPhasing": region_vcf(out_path, jobid, ".gp.vcf.gz")}.get(args.step)
        if required_input and not args.norun and not Path(required_input).is_file():
            fail(f"--step {args.step} needs [{required_input}], which does not exist. Run the previous step first.")
        full_cmd = " && ".join(step_commands[args.step])
        if args.debug:
            logger.debug(f"The full command for region {jobid} (step {args.step}) is\n{full_cmd}.")

        script_path = write_job_script(jobid, full_cmd, out_path, version=VERSION, verbose=args.verbose)
        # Each job writes its output to its own log in OUT/logs/jobs/ (see run_job()) -- 2026-12-07
        joblst.append({"jobid": jobid, "script": script_path,
                       "log": str(out_path.resolve() / "logs" / "jobs" / f"runGermline_{region_file_tag(jobid)}.log")})

    log_settings(args, beagle_threads, parallel, beagle_mem)
    if args.norun:
        logger.info(f"Generated {len(joblst)} job script(s) only (--norun); the jobs are not run:")
        for job in joblst:
            logger.info(f"  - {job['script']}")
        return

    # Run the job scripts in a pool.
    # As many jobs at once as the threads and memory allow (see plan_beagle_memory()) -- 2026-12-07
    logger.info(f"Running {len(joblst)} job(s) for {chrom_label}, {parallel} at once.")
    with Pool(processes=parallel,
              initializer=setup_logger, initargs=(args.logfile, args.log_level)) as pool:
        result = pool.map(run_job, joblst)
    # Report failed jobs and exit with an error so SLURM marks the task as failed -- 2026-11-09
    failed_jobs = [job["jobid"] for job, ok in zip(joblst, result) if not ok]
    if failed_jobs:
        fail(f"{len(failed_jobs)} of {len(joblst)} job(s) failed: {', '.join(failed_jobs)}. See the job logs in [{out_path.resolve() / 'logs' / 'jobs'}].")
    logger.info(f"All {len(joblst)} job(s) for {chrom_label} finished.")

# Disabled -- 2026-12-07: BamFilter() in germline.py now counts the reads while filtering (one pass instead of two),
# including the reads removed as flagged duplicates and by UMI collapsing. Kept as comments while testing.
# # Added by Teresa with help of ClaudeAI (09-11-26).
# def resolve_contig(bam, chrom):
#     """
#     Return the contig name used for a chromosome in a BAM file (e.g. '1' OR 'chr1') or None.
#     This function is used in count_and_filter_reads() to resolve how the chromosomes are named in a BAM file.
#
#     Args:
#         bam (pysam.AlignmentFile): Open BAM file to be filtered in count_and_filter_reads().
#         chrom (str or int): Chromosome label to look up, either with or without 'chr' prefix.
#     """
#     name = str(chrom)
#     bare_name = name[3:] if name.startswith("chr") else name
#     refs = set(bam.references)
#     for candidate in ("chr" + bare_name, bare_name):
#         if candidate in refs:
#             return candidate
#     return None
#
# # ADDED by Damian, made with ChatGPT. Edited by Teresa with help of ClaudeAI (09-11-26).
# def count_and_filter_reads(bam_path, chrom, max_mismatch, min_read_length):
#     """
#     Count and filter reads per chromosome in a BAM file, tracking discarded reads based on max_mismatch and min_read_length.
#
#     Args:
#         bam_path (str): Path to the BAM file.
#         chrom (str): Chromosome number.
#         max_mismatch (int): Maximum allowed mismatches for reads.
#         min_read_length (int): Minimum length of reads.
#
#     Returns:
#         tuple: Total reads, reads skipped due to being unmapped, discarded reads due to mismatch, secondary/supplementary reads skipped due to None type, discarded reads due to length, and retained reads.
#     """
#     # bamfile = pysam.AlignmentFile(bam_path, "rb")
#
#     chrom_label = "chr" + str(chrom).removeprefix("chr")
#     total_reads = 0
#     skipped_unmapped = 0
#     discarded_mismatch = 0
#     skipped_Nonetype = 0
#     discarded_length = 0
#     retained_reads = 0
#
#     # for read in bamfile.fetch():
#     #     total_reads += 1
#
#     #     # Skip unmapped reads — they carry no alignment position, no NM tag,
#     #     # and query_sequence is None for mate-rescued unmapped entries.
#     #     if read.is_unmapped:
#     #         continue
#
#     #     # Check mismatch
#     #     mismatch_count = read.get_tag('NM') if read.has_tag('NM') else 0
#     #     if mismatch_count > max_mismatch:
#     #         discarded_mismatch += 1
#     #         continue  # Discard read if mismatch count exceeds max_mismatch
#
#     #     # query_sequence is None for secondary/supplementary alignments that
#     #     # omit the sequence field; skip them rather than crashing on len().
#     #     if read.query_sequence is None:
#     #         continue
#
#     #     # Check read length
#     #     if len(read.query_sequence) < min_read_length:
#     #         discarded_length += 1
#     #         continue  # Discard read if it is shorter than the minimum length
#
#     #     retained_reads += 1
#
#     # bamfile.close()
#
#     # Altered version of filtering step above that incorporates resolve_contig() (Teresa -- 09-11-26).
#     with pysam.AlignmentFile(bam_path, "rb") as bam:
#         contig = resolve_contig(bam, chrom)
#         # Ensure contig for chromosome in the BAM file is correct.
#         if contig is None:
#             logger.warning(f"Contig for {chrom_label} not found in {bam_path}.")
#             return None
#         for read in bam.fetch(contig):
#             total_reads += 1
#
#             # Skip unmapped reads — they carry no alignment position, no NM tag, and query_sequence is None for mate-rescued unmapped entries.
#             if read.is_unmapped:
#                 skipped_unmapped += 1
#                 continue
#
#             # Check mismatch: NM first, then nM (STARsolo/CellRanger), as in BamFilter() in germline.py.
#             # Reads without either tag cannot be judged on mismatches and are not discarded here.
#             if read.has_tag('NM'):
#                 mismatch_count = read.get_tag('NM')
#             elif read.has_tag('nM'):
#                 mismatch_count = read.get_tag('nM')
#             else:
#                 mismatch_count = None
#             if mismatch_count is not None and mismatch_count >= max_mismatch:
#                 discarded_mismatch += 1
#                 continue  # Discard read if mismatch count meets or exceeds max_mismatch
#
#             # query_sequence is None for secondary/supplementary alignments that omit the sequence field; skip them rather than crashing on len().
#             if read.query_sequence is None:
#                 skipped_Nonetype += 1
#                 continue
#
#             # Check read length
#             if len(read.query_sequence) < min_read_length:
#                 discarded_length += 1
#                 continue  # Discard read if it is shorter than the minimum length
#
#             retained_reads += 1
#
#     # Log the filtering results # Combined seperate logger.info() lines into one to avoid results from different chromosomes overlapping (Teresa 09-11-26).
#     logger.info(
#         f"BAM File: {bam_path}\n"
#         f"Chromosome: {chrom_label}\n"
#         f"Total Reads: {total_reads}\n"
#         f"Discarded unmapped sequences: {skipped_unmapped}\n"
#         f"Discarded (mismatch >= {max_mismatch}): {discarded_mismatch}\n"
#         f"Discarded 'Nonetype' sequences: {skipped_Nonetype}\n"
#         f"Discarded (length < {min_read_length}): {discarded_length}\n"
#         f"Retained Reads: {retained_reads}"
#     )
#
#     return total_reads, skipped_unmapped, discarded_mismatch, skipped_Nonetype, discarded_length, retained_reads

# Function to perform pre-processing of bam files -- 2024-08-08
def preProcess(args):
    """
    Perform pre-processing of BAM files before variant calling.
    Args:
        args (argparse.Namespace): Parsed command-line arguments.
    """

    logger.info("Performing data preprocess before variant calling with the following arguments.")
    print_parameters_given(args)

    # UMI collapsing needs UMIs: SmartSeq2 has none, so stop before doing any work -- 2026-11-09
    # CEL-Seq2 is allowed since 2026-12-07: the cell barcode and UMI are read from the read name -- 2026-12-07
    if args.umi_collapse and args.platform_library == "smartseq2":
        fail("--umi-collapse cannot be used with --platform-library smartseq2: SmartSeq2 has no UMIs.")

    if not os.path.isfile(args.bamFile):
        fail(f"The list of bam file(s) '{args.bamFile}' cannot be found!")

    # Create necessary directories -- 2024-09-17
    if args.verbose:
        logger.info(f"> Checking the existence of the necessary output directories. If they do not exist, they will be created.")
    if not args.out:
        fail(f"Output directory not specified!")
    # The empty preprocess/ and scripts/ folders are no longer created; nothing uses them. BamFilter() creates OUT/Bam -- 2026-12-07
    # prepare_output_dirs(args.out, ['preprocess', 'scripts'], verbose=args.verbose)
    Path(args.out).mkdir(parents=True, exist_ok=True)

    # Read and check the list of BAM files once -- 2026-12-07
    # Blank lines and lines starting with '#' are skipped (a blank line used to stop the run with a confusing
    # error). Sample IDs may only contain letters, digits, '.', '_' and '-': they become part of file paths and
    # of the read group, so e.g. '../x' or a space cannot write outside the output folder or break a command.
    # A sample ID listed twice stops the run: its filtered BAMs would silently overwrite the first one's.
    samples = []  # [sample ID, BAM path] per sample
    first_line_of = {}
    if args.verbose:
        logger.info(f"> Checking the existence of the bam files.")
    with open(args.bamFile) as f_in:
        for line_number, line in enumerate(f_in, start=1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            record = [field.strip() for field in line.split(",")]
            if len(record) != 2:
                fail(f"Line {line_number} of [{args.bamFile}] does not have exactly 2 comma-delimited columns "
                     f"(sample ID, BAM path): [{line}].")
            sample_id, bam = record
            if args.verbose:
                logger.info(f"> Checking sample {sample_id}")
            if not SAMPLE_ID_PATTERN.fullmatch(sample_id):
                fail(f"Line {line_number} of [{args.bamFile}]: sample ID [{sample_id}] may only contain letters, digits, "
                     f"'.', '_' and '-', and must not start with '.' or '-'.")
            if sample_id in first_line_of:
                fail(f"Sample ID [{sample_id}] is listed twice in [{args.bamFile}], on lines {first_line_of[sample_id]} "
                     f"and {line_number}; its filtered BAMs would overwrite each other.")
            first_line_of[sample_id] = line_number
            bam_path = Path(bam)
            if not bam_path.is_file():
                fail(f"BAM file '{bam}' cannot be found!")
            # Accept both index conventions: file.bam.bai and file.bai -- 2026-11-09
            if not Path(str(bam_path) + ".bai").is_file() and not bam_path.with_suffix(".bai").is_file():
                fail(f"BAM index for '{bam}' is missing (looked for '{bam_path}.bai' and '{bam_path.with_suffix('.bai')}')!")
            samples.append(record)
    if not samples:
        fail(f"The list of bam file(s) [{args.bamFile}] has no samples.")
    sample = [record[0] for record in samples]  # sample IDs, used by the disabled BAM list code below

    # Handle UMI collapse and UMI tag -- 2024-09-18
    # 10x: the UMI is in a BAM tag ('UB' by default) and the cell barcode in the CB tag.
    # CEL-Seq2: both are in the read name ('...BC-<barcode>_UMI-<umi>...') -- 2026-12-07
    if args.umi_collapse:
        umi_collapse = True
        if args.platform_library == "celseq2":
            umi_source = "read_name"
            umi_tag = None
            if isinstance(args.umi_collapse, str):
                logger.warning(f"--umi-collapse {args.umi_collapse}: the tag is ignored for CEL-Seq2, where the UMI is read from the read name.")
        else:
            umi_source = "tag"
            umi_tag = args.umi_collapse if isinstance(args.umi_collapse, str) else "UB"
    else:
        umi_collapse = False
        umi_source = None
        umi_tag = None

    para_lst = []
    # Process each sample in parallel -- 2024-09-18
    # A list of bam files for each sample is expected
    # sample1, /path/to/sample1.bam
    # sample2, /path/to/sample2.bam
    for record in samples:  # [sample ID, BAM path], checked above -- 2026-12-07
        if args.verbose:
            logger.info(f"> PreProcessing sample {record[0]}")
        logger.debug("PreProcessing sample {}".format(record[0]))
        # Process chromosome 1-22 -- 2024-09-16
        if args.verbose:
            logger.info(f"  - Processing chromosomes 1-22, X...")
        for chrom in range(1, 23):
            if args.debug:
                logger.debug(f"chromosome [{chrom}]")
            para_single = dict(
                chrom="chr" + str(chrom), # Add the chromosome number to the chromosome name, make strings of the numbers
                out=str(Path(args.out)),
                sample_id=record[0], # record[0] is the sample ID and this assigned here
                bamFile=record[1], # record[1] is the path to the bam file and this assigned here
                max_mismatch=args.max_mismatch,
                samtools=samtools,
                platform_library=args.platform_library,
                verbose=args.verbose,
                debug=args.debug,
                min_read_length=args.min_read_length,
                umi_collapse=umi_collapse,  # Pass umi_collapse flag
                umi_tag=umi_tag,  # Pass umi_tag if provided
                umi_source=umi_source,  # 'tag' (10x) or 'read_name' (CEL-Seq2) -- 2026-12-07
            )
            para_lst.append(para_single)

            # # --- Quick read count --- ADDED by Damian, made with ChatGPT.
            # bam_path = record[1]
            # try:
            #     bamfile = pysam.AlignmentFile(bam_path, "rb")
            #     read_count = bamfile.count(
            #         contig="chr" + str(chrom))
            #     bamfile.close()
            #     print(
            #         f"BAM {bam_path} has {read_count} reads on chromosome chr{chrom}")
            #     # Here we call count_and_filter_reads for each BAM file, which already logs stats
            #     count_and_filter_reads(bam_path, args.max_mismatch,
            #                            args.min_read_length)
            # except ValueError as e:
            #     print(
            #         f"Could not count reads for chr{chrom} in BAM {bam_path}: {e}")

        # Process chromosome X -- 2024-09-17
        for chrom in ["X"]:
            if args.debug:
                logger.debug(f"chromosome [{chrom}]")
            para_single = dict(
                chrom="chr" + chrom, # Add the chromosome number to the chromosome name
                out=str(Path(args.out)),
                sample_id=record[0], # record[0] is the sample ID and this assigned here
                bamFile=record[1], # record[1] is the path to the bam file and this assigned here
                max_mismatch=args.max_mismatch,
                samtools=samtools,
                platform_library=args.platform_library,
                verbose=args.verbose,
                debug=args.debug,
                min_read_length=args.min_read_length,
                umi_collapse=umi_collapse,  # Pass umi_collapse flag
                umi_tag=umi_tag,  # Pass umi_tag if provided
                umi_source=umi_source,  # 'tag' (10x) or 'read_name' (CEL-Seq2) -- 2026-12-07
            )
            para_lst.append(para_single)

            # # --- Quick read count --- ADDED by Damian, made with ChatGPT.
            # bam_path = record[1]
            # try:
            #     bamfile = pysam.AlignmentFile(bam_path, "rb")
            #     read_count = bamfile.count(contig="chr" + chrom)
            #     bamfile.close()
            #     print(
            #         f"BAM {bam_path} has {read_count} reads on chromosome chr{chrom}")
            #     # Here we call count_and_filter_reads for each BAM file, which already logs stats
            #     count_and_filter_reads(bam_path, args.max_mismatch,
            #                            args.min_read_length)
            # except ValueError as e:
            #     print(
            #         f"Could not count reads for chr{chrom} in BAM {bam_path}: {e}")

    # Run the BamFilter function in parallel for each chromosome from the germline.py module -- 2024-09-16
    # The initializer attaches the log file in each worker, so BamFilter messages reach --logfile -- 2026-11-09
    with Pool(processes=args.nthreads, initializer=setup_logger, initargs=(args.logfile, args.log_level)) as pool:
        result = pool.map(BamFilter, para_lst)

    # Read counts per sample and chromosome, counted by BamFilter() while filtering -- 2026-12-07
    # One table per sample in OUT/Bam/, for QC across samples; the counts are also in the log.
    columns = ["sample_id", "chrom", "total", "unmapped", "secondary", "qcfail", "duplicate",
               "mismatch", "short", "umi_duplicate", "written"]
    for sample_id in sample:
        stats_path = Path(args.out) / "Bam" / f"{sample_id}.filter_stats.tsv"
        with stats_path.open("w") as stats_file:
            stats_file.write("\t".join(columns) + "\n")
            for stats in result:
                if stats["sample_id"] == sample_id:
                    stats_file.write("\t".join(str(stats[c]) for c in columns) + "\n")
        logger.info(f"Read counts per chromosome written to [{stats_path}].")

    # Disabled -- 2026-12-07: BamFilter() now counts the reads while filtering; this read every input BAM a second
    # time, one chromosome after the other, and its counts ignored UMI collapsing. Kept as comments while testing.
    # # Relocating read count based on new count_and_filter_reads() function (Teresa with help of ClaudeAI -- 09-11-2026)
    # for para in para_lst:
    #     count_and_filter_reads(para["bamFile"], para["chrom"], para["max_mismatch"], para["min_read_length"])

    # Disabled -- 2026-12-07: germline builds the per-chromosome BAM lists of the whole study itself
    # (OUT/ListedBamsPerChr/chrN.lst, see build_chromosome_bam_list()); nothing reads these per-sample lists.
    # Kept as comments while testing.
    # # Create bam file list for chromosomes 1-22, X
    # if args.verbose:
    #     logger.info(f"> Creating the bam file list for each chromosome, 1-22, X.")
    # out_path = Path(args.out)
    # for chr in list(range(1, 23)) + ["X"]:
    #     if args.debug:
    #         logger.debug(f"chromosome [{chr}]")
    #     bamlist_path = out_path / "Bam" / f"chr{chr}.filter.bam.lst"
    #     with bamlist_path.open("w") as bamlist:
    #         for s in sample:
    #             bam_file = out_path / "Bam" / f"{s}_chr{chr}.filter.bam"
    #             bamlist.write(str(bam_file) + "\n")

    # Disabled -- 2026-11-09: args.study never exists, so this wrote a runGermline_study.sh that sorted a non-existent VCF.
    # # Write a SLURM/script file for preprocessing using the shared helper
    # jobid = args.study if hasattr(args, 'study') else 'study'
    # command = f'echo "[MonopogenLite.py --preProcess] Done preprocessing {jobid}."'
    # write_job_script(jobid, command, out_path, version=VERSION, verbose=args.verbose)

# Main function -- 2024-08-08
def main():
    """
    Main function to parse command-line arguments and execute
    the appropriate subcommand.
    """

    parser = argparse.ArgumentParser(
        description=f"""
{VERSION_NAME} v{VERSION} ({VERSION_DATE})
MonopogenLite: SNV calling and phasing from single-cell sequencing data.""",
        epilog=f"""\n
Available subcommands: preProcess, germline\n
To see help for each subcommand, use:\n
python MonopogenLite.py preProcess --help\n
python MonopogenLite.py germline --help\n\n
+ {VERSION_NAME} v{VERSION}. {COPYRIGHT} + \n
{COPYRIGHT_TEXT}""",
        formatter_class=argparse.RawTextHelpFormatter)

    # Add --logfile argument to the main parser BEFORE subparsers
    parser.add_argument('--logfile', required=False,
                        help="Optional log file path. Default: OUT/logs/MonopogenLite.<subcommand>[.chrN].YYYYMMDD-HHMMSS.log, one per run.")

    # Create a subparser object for subcommands (e.g., preProcess, germline)
    subparsers = parser.add_subparsers(title='Subcommands', dest="subcommand", help="Choose one of the available subcommands.")
    # Define a common parser for arguments that both subcommands share (if needed)
    common_parser = argparse.ArgumentParser(add_help=False)

    # Add the subcommand for 'preProcess'
    parser_preProcess = subparsers.add_parser('preProcess', parents=[common_parser],
    help='Preprocess BAM files before variant calling.',
    description='Preprocess of BAM files including removing reads with high alignment mismatches. Default mismatch threshold is 3.',
    formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser_preProcess.add_argument('-b', '--bamFile', required=True,
                                    help="The comma-separated list of bam-files for the study sample. The first column should have the sampleID, and the second column the location of the corresponding bam-file. The bam-files should be sorted and indexed (file.bam.bai or file.bai). If there are multiple samples, each row with each sample. The sampleID is used as the sample name in the VCF. Required.")
    parser_preProcess.add_argument('-o', '--out', required=True,
                                    help="The output directory. The output will be saved in the output directory. Required.")
    # Not needed for preProcess (it does not run Beagle); still accepted so existing scripts keep working -- 2026-12-07
    parser_preProcess.add_argument('-a', '--app-path', required=False, default=None,
                                    help="Not used by preProcess (only germline runs Beagle); accepted for compatibility with existing scripts.")
    parser_preProcess.add_argument('-m', '--max-mismatch', required=False, type=int, default=3,
                                    help=(
                                        "Mismatch threshold for reads used in variant calling: reads with this many or more "
                                        "mismatches (NM tag, or nM for STAR-based BAMs) are removed. "
                                        "The default of 3 keeps reads with at most 2 mismatches, as in the original Monopogen."
                                    ))
    parser_preProcess.add_argument('-t', '--nthreads', required=False, type=int, default=1,
                                    help="Number of chromosomes filtered in parallel (BAM filtering of chromosomes 1-22 and X). Default is 1.")
    parser_preProcess.add_argument('-l', '--platform-library', required=True, choices=['10x','smartseq2','celseq2'],
                                    help=(
                                        "The platform library used for sequencing. Required. "
                                        "Use '10x' for 10x Genomics RNA-seq (CellRanger) and 10x ATAC-seq (CellRanger ATAC). "
                                        "Use 'smartseq2' for SmartSeq2/STARsolo full-length RNA-seq. "
                                        "Use 'celseq2' for CEL-Seq2 (e.g. bowtie2-based pipelines). "
                                        "It does not change the read filtering: it sets the read group fields of the filtered BAMs "
                                        "(PL from the input BAM, else ILLUMINA; 10x also adds LB and PU) and where --umi-collapse finds the UMI (10x: BAM tag; "
                                        "celseq2: read name; smartseq2: not allowed)."
                                    ))
    parser_preProcess.add_argument('--min-read-length', required=False, type=int, default=30,
                                    help="The minimum read length for variant calling. Default is 30.")
    parser_preProcess.add_argument('-u', '--umi-collapse', required=False, nargs='?', const=True, default=None,
                                    help=(
                                        "Collapse PCR duplicates by UMI: reads that share the cell barcode, UMI, start position and "
                                        "strand come from one molecule, and only the read with the highest mapping quality is kept. "
                                        "PCR duplicates are not independent evidence (a PCR error is copied into every duplicate), so they "
                                        "should not count for genotype calling. Recommended for CEL-Seq2 (--platform-library celseq2), "
                                        "whose BAMs do not flag duplicates: the cell barcode and UMI are read from the read name "
                                        "('BC-<barcode>_UMI-<umi>'). Not needed for 10x CellRanger BAMs: CellRanger already flags "
                                        "duplicates, and preProcess removes flagged duplicates; for 10x the UMI is read from a BAM tag "
                                        "(optionally give the tag; the default is 'UB') and the cell barcode from the CB tag. Not possible "
                                        "for SmartSeq2 (no UMIs; refused) and 10x ATAC-seq (no UMIs; CellRanger ATAC flags duplicates by "
                                        "position). Reads without a UMI are kept as they are."
                                    ))
    parser_preProcess.add_argument('-v', '--verbose', action='store_true',
                                    help="Increase output verbosity.")
    parser_preProcess.add_argument('-d', '--debug', action='store_true',
                                    help="For debugging, specifically for installed tools.")
    # Set the default function to run when 'preProcess' is called
    parser_preProcess.set_defaults(func=preProcess)

    # Add the subcommand for 'germline'
    parser_germline = subparsers.add_parser('germline', parents=[common_parser],
    help='Germline variant genotype calling and phasing.',
    description='Perform germline variant calling and phasing from single-cell sequencing data.',
    formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser_germline.add_argument('-r', '--region', required= True,
                                help="The genome regions for variant calling: one region per line, either 'chromosome' (whole chromosome) or 'chromosome,start,end'. Chromosomes may be written with or without 'chr' and in any order; a chromosome may have several regions. Blank lines and lines starting with '#' are ignored. Required.")
    parser_germline.add_argument('-s', '--step', required=False, default="all", choices=['varScan', 'varProb' , 'varPhasing', 'all'],
                                help=("Run germline variant calling step by step. "
                                      "varScan: call variants with bcftools (and sort and index the unphased VCF); "
                                      "varProb: genotype probabilities with Beagle (needs the varScan output); "
                                      "varPhasing: phase genotypes with Beagle (needs the varProb output); "
                                      "all: all three steps. Default is all."))
    parser_germline.add_argument('--preprocess-dir', required=False, default=None,
                                help=("Directory holding one preProcess output folder per sample (each with a Bam/ folder). "
                                      "Used to build OUT/ListedBamsPerChr/chrN.lst when that list does not exist yet. "
                                      "Default: the --out directory."))
    parser_germline.add_argument('-o', '--out', required=True,
                                help="The output directory, usually the study folder holding the monopogen_<sample> preProcess folders. Job scripts, BAM lists and VCFs are written here. Required.")
    parser_germline.add_argument('-g', '--reference', required= True,
                                help="The human genome reference (FASTA) used for alignment. Required.")
    parser_germline.add_argument('-p', '--imputation-panel', required= True,
                                help="Directory with the population-level variant panel for variant phasing, one VCF per chromosome, such as 1000 Genomes phase 3 high-coverage b38 data. Required.")
    parser_germline.add_argument('-a', '--app-path', required=True,
                                help="The app library path; it should contain (a symlink to) beagle.jar. Required.")
    parser_germline.add_argument('-t', '--nthreads', required=False, type=int, default=1,
                                help="Number of threads. Beagle uses half of them (at least 1); with several regions per chromosome, as many region jobs run at once as the threads and the memory allow (see --beagle-mem). Default is 1.")
    parser_germline.add_argument('--beagle-mem', required=False, type=int, default=None,
                                help=("Java heap per Beagle run in GB. Default: in a SLURM job, 80%% of the job's memory shared "
                                      "equally between the region jobs that run at once; outside SLURM, 20 GB. When given in a "
                                      "SLURM job, fewer region jobs run at once if needed, and the run stops if one Beagle run "
                                      "does not fit."))
    parser_germline.add_argument('-n', '--norun', action='store_true',
                                help="Generate the job scripts only. The jobs will not be run.")
    parser_germline.add_argument('-v', '--verbose', action='store_true',
                                help="Increase output verbosity")
    parser_germline.add_argument('-d', '--debug', action='store_true',
                                help="For debugging, specifically for installed tools and some intermediate steps.")
    parser_germline.add_argument('-c', '--chromosome', required=True,
                                 help="Chromosome to call: 1-22 or X, with or without 'chr'. All regions of this chromosome in --region are processed. Required.")

    # Set the default function to run when 'germline' is called
    parser_germline.set_defaults(func=germline)

    # Add --version argument to the main parser
    parser.add_argument('--version', action='version', version=f'{VERSION_NAME} {VERSION} ({VERSION_DATE})')

    # Parse the arguments
    args = parser.parse_args()

    # If no subcommand is provided, print the help and exit
    if args.subcommand is None:
        # if no command is specified, print help and exit
        print("Please specify one subcommand ('preProcess' or 'germline')! Exiting!")
        print("-"*80)
        parser.print_help()
        sys.exit(1)

    # Setup file logging (before subcommand logic)
    # One log file per run by default, in OUT/logs/ (see default_logfile()) -- 2026-12-07
    logfile_path = args.logfile or default_logfile(args)
    Path(logfile_path).parent.mkdir(parents=True, exist_ok=True)
    # Kept in args so worker processes can attach the same log file at the same level (see the Pool initializers) -- 2026-11-09
    args.log_level = logging.DEBUG if getattr(args, "debug", False) else logging.INFO
    setup_logger(logfile_path, args.log_level)
    args.logfile = logfile_path
    logger.info(f"{VERSION_NAME} v{VERSION} ({VERSION_DATE}) {args.subcommand}")
    logger.info(f"Command: {shlex.join(sys.argv)}")
    logger.info(f"Log file: {logfile_path}")

    # Find the tools this subcommand needs; stop with one message listing everything that is missing -- 2026-12-07
    find_tools(args)

    # Execute the corresponding function for the subcommand
    # An unexpected error is logged with its traceback (also in the log file) and ends the run with exit code 1 -- 2026-12-07
    try:
        args.func(args)
    except SystemExit:
        raise
    except Exception:
        logger.exception(f"{VERSION_NAME} {args.subcommand} stopped with an unexpected error.")
        sys.exit(1)

    logger.info(f"{VERSION_NAME} {args.subcommand} finished successfully.")

# Main function -- 2024-08-08
if __name__ == "__main__":
    main()
