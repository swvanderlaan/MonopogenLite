# 📜 CHANGELOG.md — MonopogenLite

All notable changes to `MonopogenLite` will be documented in this file.

## 🛠️ v1.4.22 -- 2026-12-14
### Read group and log message
- 🧾 The preProcess log said "Platform library: celseq2; platform (PL) is assumed ILLUMINA", which read as if Illumina owns the method. 10x, SmartSeq2 and CEL-Seq2 are library preps; the read-group field PL is the sequencing platform. The message now depends on the input BAM: "Library prep: 10x; PL = ILLUMINA (from the upstream read group)." when its read groups have a PL (CellRanger writes one), else "Library prep: celseq2; PL = ILLUMINA (sequencing platform was not recorded; assumed ILLUMINA)." It is logged always, next to the read-group message (was only with --verbose). A warning if the upstream read groups have different PLs.
- 🔧 The filtered BAMs get a PL for every library prep (was only 10x): the upstream PL when there is one, else ILLUMINA. 10x still also gets `LB` and `PU`. bcftools tells samples apart by `SM`, not `PL`: genotypes do not change. `--platform-library` help updated.

## 🛠️ v1.4.21 -- 2026-12-07
### Personal data and repository clean-up
- 🔒 No personal mail address in the repository any more: removed from the `#SBATCH` headers of `src/runGermline.sh` (v1.3.1) and `src/runPreprocess.sh` (v1.2.9), and as default of `src/variant_ref_create.sh` (v1.0.9) and `src/variant_ref_checker_submit.sh` (v1.0.4). Give `--mail-user=<your-email>` to `sbatch`, or set `MAIL_USER` (or `--mailuser`) for the scripts that submit jobs themselves. These scripts, and `src/makediploidmalesX_submit.sh` (v1.1.9), only ask SLURM for mail when an address is given; an empty `--mail-user` was an error.
- 🔒 No personal paths: the SLURM logs of `runGermline.sh`, `runPreprocess.sh` and `cellsnp_vcf_merger_submit.sh` go to the folder `sbatch` is called from instead of a personal folder; commented-out Utrecht paths and a personal path in a comment of `MonopogenLite.py` are removed. The shared MetaPlaq paths on Rivanna stay as defaults.
- 🔒 `.gitignore`: the 47 lines with Athero-Express sample IDs are replaced by generic patterns (`example/Bam/`, `example/monopogen_*/`, `*.bam`, `*.bai`, ...).
- 🗑️ `example/runGermline_ae.sh`, `example/runPreprocess_ae.sh` and `example/runVCFmerge_ae.sh` are removed: they held Athero-Express sample IDs and a personal mail address, and they ran germline per sample without `--chromosome`, which no longer works.
- ✨ New generic examples with placeholder paths: `example/runPreprocess_example.sh` (one sample per SLURM array task), `example/runGermline_example.sh` (one chromosome per task) and `example/regions_example.lst` (all chromosomes, with an example of splitting one).
- 🗑️ The generated `submit_makediploidmalesX.sbatch`, `submit_concatindexdiploidmalesX.sbatch` and `submit_variant_ref_checker.sbatch` are removed from the repository root. `makediploidmalesX_submit.sh` and `variant_ref_checker_submit.sh` now write them next to their output instead of into the MonopogenLite folder, and `submit_*.sbatch` is ignored.
- 🐛 `src/variant_ref_create.sh` (v1.0.8): `--version`, `--help` and a successful run end with exit code 0; `print_version` always exited with 1, so every run looked failed.
- 📄 `apps/COPYING`: the full GPLv3 text, which has to go along with `beagle.jar`.
- 📝 `README.md`: where SLURM logs go, how to get mail, and the new examples.
- ⚠️ The removed sample IDs and mail addresses are still in the git history; cleaning the history is a separate step.


## 🛠️ v1.4.20 -- 2026-12-07
### Downloads and beagle.jar
- 🔒 `src/variant_ref_create.sh` (v1.0.7): The 1000 Genomes panel is downloaded over https instead of http, with `wget -c` (a broken download resumes instead of leaving `FILE.1`), and every file is checked against the md5 checksums EBI publishes (`20220804_manifest.txt`; a copy is in `resources/1kGP_high_coverage_20220422_phased_panel.md5`). A missing or wrong checksum fails the download job, so the filter jobs (`afterok`) do not start on a damaged file. The download job stops at the first error (`set -euo pipefail`).
- 🔒 `apps/README.md`: Where `apps/beagle.jar` comes from (Beagle 4.1, `beagle.27Jan18.7e1.jar`, Browning lab, same size as the published file), its SHA-256 (also in `apps/beagle.jar.sha256`), its licence (GPLv3, included unchanged) and citation.
- 🔒 `germline` checks the SHA-256 of `beagle.jar` and logs a warning if it is not `beagle.27Jan18.7e1.jar` (e.g. a Beagle 5 jar, which has no `gl=` option).
- 🧹 `.gitignore`: `.DS_Store` files are ignored.


## 🛠️ v1.4.19 -- 2026-12-07
### Beagle memory and regions
- 🐛 `germline`: Every Beagle run got `-Xmx20g`, so with several regions two runs at once asked for 40 GB in a 32 GB SLURM job. Now `plan_beagle_memory()` decides how many region jobs run at once and the Java heap per Beagle run: in a SLURM job, 80% of the job's memory (`SLURM_MEM_PER_NODE`, or `SLURM_MEM_PER_CPU` × CPUs) is shared equally between the jobs that run at once (e.g. 32 GB, `--nthreads 8`: 2 jobs, 12 GB each; a whole chromosome alone: 25 GB); outside SLURM each run gets 20 GB as before. The numbers are logged, with a warning below 8 GB per run.
- ✨ New option `germline --beagle-mem <GB>`: the Java heap per Beagle run. In a SLURM job, fewer region jobs run at once if needed, and the run stops with a clear message if one Beagle run does not fit.
- ⚡ Beagle gets the region instead of the whole chromosome (`chrom=chr1:1-50000` instead of `chrom=chr1`), so a region job no longer reads the whole chromosome of the imputation panel. A whole-chromosome region stays `chrom=chr1`. No margin around the region is needed: with `impute=false` Beagle only uses the markers of the input VCF, which bcftools called in the region only. Tested with the real `beagle.jar` on two regions: genotype probabilities identical to `chrom=chr1`; phased genotypes the same up to the (arbitrary) order of the two haplotypes.


## 🛠️ v1.4.18 -- 2026-12-07
### Duplicate reads per platform
- ✨ `preProcess --umi-collapse` now works for CEL-Seq2 (`--platform-library celseq2`): the cell barcode and UMI are read from the read name (`BC-<barcode>_UMI-<umi>`). CEL-Seq2 BAMs do not flag duplicates, so without it their PCR duplicates were used for calling; this is the case for Athero-Express (`Athero_express_umcu`, the only CEL-Seq2 study in MetaPlaq). Tested on a test BAM: 7 reads from 3 molecules (plus one read without UMI) became 4 reads, each molecule keeping its read with the highest mapping quality.
- 📝 The documentation said duplicate reads are kept because "they add depth". That was wrong: `bcftools mpileup` never used flagged duplicates, and duplicates are not independent evidence (a PCR error is copied into every duplicate). The `--umi-collapse` and `--platform-library` help and the README now describe the handling per platform: 10x RNA and ATAC: duplicates flagged by CellRanger are removed (since v1.4.17), `--umi-collapse` is not needed; CEL-Seq2: `--umi-collapse` is recommended; SmartSeq2: no UMIs, all reads are kept, `--umi-collapse` is refused.
- 🧾 The "nothing was collapsed" warning now only appears for a chromosome that had reads but none with a UMI, not for chromosomes without reads.
- 🧾 With `--platform-library celseq2`, a tag given to `--umi-collapse` is ignored with a warning.


## 🛠️ v1.4.17 -- 2026-12-07
### BAM filtering in one pass (same calls, smaller BAMs, faster)
- ⚡ `germline.py` `BamFilter()`: Secondary, QC-failed and duplicate-flagged reads are now removed, as unmapped reads already were. `bcftools mpileup` ignores these reads by default (`--skip-any-set UNMAP,SECONDARY,QCFAIL,DUP`), so the calls do not change, but the filtered BAMs are smaller and `mpileup` reads less. Supplementary reads are kept, as `mpileup` uses them. CellRanger (RNA and ATAC) flags duplicates; STARsolo SmartSeq2 and CEL-Seq2 BAMs usually do not, so for those little changes. Tested on a test BAM with reads of every flag: identical calls before and after, filtered BAM 35% smaller.
- 🧾 The germline `mpileup` command now spells out `--skip-any-set UNMAP,SECONDARY,QCFAIL,DUP` (its default), so the filter is visible and does not depend on the bcftools default.
- 📊 `BamFilter()` counts the reads while filtering and logs one message per chromosome: total, removed as unmapped, secondary, QC-failed, flagged duplicate, too many mismatches, too short, UMI duplicates, and written. `preProcess` also writes the counts per chromosome to `OUT/Bam/<sampleID>.filter_stats.tsv`. This replaces `count_and_filter_reads()` and `resolve_contig()` (disabled; kept as comments while testing), which read every input BAM a second time, one chromosome after the other, and whose counts did not include UMI collapsing.
- ⚡ `BamFilter()` adds the `chr` prefix to the contig names in the header of the filtered BAM while writing it (reads refer to contigs by position, so the reads need no change). This replaces `addChr()` (disabled; kept as comments while testing), which rewrote the whole filtered BAM a second time.
- 🐛 `preProcess`: The worker processes now get the log level, so `--debug` messages from `BamFilter()` also appear with `--debug`.
### Documentation
- 📝 `README.md`: Describes which reads `preProcess` removes, the read count table, and the `chr` prefix. The sentence "Duplicate reads are kept: they add depth" was wrong for CellRanger BAMs and is removed; the duplicate handling per platform follows in the next version.


## 🛠️ v1.4.16 -- 2026-12-07
### Input checks
- 🔒 `germline`: Every line of the region file is checked, not only those of the requested chromosome: start and end must be whole numbers with 1 ≤ start ≤ end. Previously they were not checked and ended up unquoted in the job scripts, so a line like `chr1,1,100;rm -rf ~` would have run `rm -rf ~`. A region listed twice stops the run (it would write the same files twice). Lines for chromosomes other than 1-22 and X are ignored with one warning instead of silently, and listing a whole chromosome together with parts of it gives a warning (they overlap).
- 🧹 The region file is checked once, by `read_regions_for_chromosome()`; the separate check in `germline.py` `validate_user_setting_germline()` is disabled (kept as comments while testing).
- 🔒 `preProcess`: The `--bamFile` list is read and checked once. Sample IDs may only contain letters, digits, `.`, `_` and `-` (not starting with `.` or `-`): they become part of file paths and the read group, so e.g. `../x` could write outside the output folder. A sample ID listed twice stops the run with both line numbers (its filtered BAMs would overwrite the first one's). Blank lines and lines starting with `#` are skipped; a blank line used to stop the run with a confusing error. All 270 `sample_name` and `metaplaq_id` values in the MetaPlaq metadata meet these rules.
### Quoting and shell use
- 🔒 `MonopogenLite.py`: Every path and region in the generated job scripts (bcftools, Beagle, sort and index) is quoted with `shlex.quote()`, so paths with spaces or shell characters can no longer break or change the commands. Tested with absolute paths containing spaces.
- 🔒 `os.system()` is gone: `write_slurm_script()` uses `os.chmod()` and `germline.py` `BamFilter()` uses `os.makedirs()`.
- 🔒 `cellsnp_vcf_merger.py` (v1.2.1): `run_cmd()` takes a list of arguments and runs without `shell=True`; failed commands are also logged. Study names with spaces still do not work: `bcftools reheader` splits sample names at spaces.
### File names
- 🔧 Regions are written `chr1:1-50000` in bcftools commands and logs, and `chr1_1-50000` in file names (`monopogen_chr1_1-50000_sorted.vcf.gz`, `runGermline_chr1_1-50000.sh`, `logs/jobs/runGermline_chr1_1-50000.log`); colons in file names cause trouble in some tools. A whole chromosome keeps its name (`monopogen_chr1_sorted.vcf.gz`), which molqtl_scrnaseq uses.


## 🛠️ v1.4.15 -- 2026-12-07
### Tool checks
- 🐛 `MonopogenLite.py`: One check, `find_tools()`, finds the tools a subcommand needs and stops with one error listing everything that is missing, e.g. `Missing tool(s): [bcftools] is not on PATH; [beagle.jar] is not in --app-path [apps]`. Previously `main()` printed "not found" for a missing tool and carried on, so the run crashed later with a `NameError`.
- 🧾 Only the tools that are used are checked: `preProcess` needs `samtools`; `germline` needs `bcftools`, `java` and `beagle.jar`. The location and version of each are logged (also the Beagle version, e.g. `beagle.27Jan18.7e1.jar (version 4.1)`).
- 🧹 `germline.py` `check_dependencies()` and `MonopogenLite.py` `log_tool_versions()` are disabled (replaced by `find_tools()`; kept as comments while testing). Tools and `beagle.jar` are no longer checked twice.
- 🔧 `preProcess --app-path` is no longer required: `preProcess` does not run Beagle. It is still accepted, so existing scripts keep working. The README example no longer passes it.
### vcftools removed
- 🗑️ `vcftools` was required everywhere but never used. It is removed from the tool checks, from `environment.yml`, from the README, and from the tool checks in `src/runGermline.sh`, `src/runPreprocess.sh` and `src/cellsnp_vcf_merger_submit.sh`. Existing environments that still have it keep working.


## 🛠️ v1.4.14 -- 2026-12-07
### Logging
- 🧾 One log file per run: the default is now `OUT/logs/MonopogenLite.<subcommand>[.chrN].<YYYYMMDD-HHMMSS>.log` (e.g. `MonopogenLite.germline.chr1.20261207-143000.log`). Previously all 23 germline array tasks of a study wrote to the same `OUT/MonopogenLite.YYYYMMDD.log`, so their lines were mixed. `--logfile` still overrides the default.
- 🧾 Every germline job writes its full output (bcftools, Beagle progress, the "skipping Beagle" message, start and end time) to its own log, `OUT/logs/jobs/runGermline_<region>.log`. The main log gets one line when a job starts and one when it ends, with its duration; for a failed job also the last 20 lines of its job log. Previously the output of a successful job was discarded. The new `run_job()` in `MonopogenLite.py` replaces `runCMD()` in `germline.py` (kept as comments while testing) and runs the job script without `shell=True`.
- 🧾 All messages go through the shared logger, so they reach both the screen (the SLURM `.out` file) and the log file. Errors that used to be `print("ERROR: ...")` + `sys.exit(1)` now use `fail()`; `--debug` messages are logged at DEBUG level, which is only shown with `--debug`.
- 🧾 Each run starts by logging the version, the full command line and the log file. An unexpected error is logged with its traceback (also in the log file) and ends the run with exit code 1. The last message is now "MonopogenLite <subcommand> finished successfully." instead of "Success! See instructions above."
- 🧾 `germline`: The settings are logged once (also with `--norun`); the version and copyright banners are no longer printed.


## 🛠️ v1.4.13 -- 2026-12-07
### Clean-up (no change in results)
- 🧹 `MonopogenLite.py`, `germline.py`: Removed unused imports (`glob`, `re`, `time`, `multiprocessing as mp`, `pandas`, `numpy`, `gzip`, `VariantFile`, `argparse` in `germline.py`, and the second `import pysam`) and the unused `LIB_PATH`, `PIPELINE_BASEDIR` and `CFG_DIR` globals, which pointed to folders that do not exist.
- 🧹 `MonopogenLite.py`: `error_check()` and `prepare_output_dirs()`, and `germline.py`: `robust_get_tag()` are disabled (unused; kept as comments while testing).
- 🗑️ `preProcess` no longer writes `OUT/Bam/chrN.filter.bam.lst` or the empty `preprocess/` and `scripts/` folders. `germline` builds the per-chromosome BAM lists of the whole study itself (`OUT/ListedBamsPerChr/chrN.lst`, since v1.4.7), and nothing read these files. The code is kept as comments while testing.
- 🧹 `germline.py` `BamFilter()`: The variables `chr` and `id` are renamed `chrom` and `sample_id` (they hid Python built-ins); the keys passed by `preProcess` are renamed accordingly. The output BAM path is built once.
- 🧹 `MonopogenLite.py`: `nthreads_downsample` is renamed `beagle_threads`: it is the number of Beagle threads, nothing is downsampled. The `germline` settings summary now reads "Beagle threads per job".
- 🧹 `MonopogenLite.py`: Solved FIXME comments rewritten as plain explanations (`bcftools call` after `mpileup`; Damian's 2026-01-24 correction of the Beagle `gl=`/`gt=` paths); docstrings corrected ("region cd", "threads to use for downsampling").
- 🧹 `MonopogenLite.py` `germline()`: Removed the dated "NEW code" notes and an outdated note about `build_sample_commands()`; the region loop is indented with 8 instead of 12 spaces. Commented-out commands are kept while testing.
### Job scripts
- 🧾 The generated `runGermline_<region>.sh` scripts call themselves `MonopogenLite v<version> germline` instead of `germline.py`, and their header records when and with which command line they were created.


## 🛠️ v1.4.12 -- 2026-11-10
### Documentation
- 📝 `README.md`: Added how to update the environment with `micromamba` (e.g. on UVA Rivanna, where `mamba` is an alias for `micromamba`), which has no `env update`: `micromamba install -n monopogen -f environment.yml`, or remove and recreate the environment for an exact match.


## 🛠️ v1.4.11 -- 2026-11-09
### Options
- 🗑️ `germline --max-softClipped` removed. It never had any effect (also not in the original Monopogen) and was hidden since v1.4.8; no script passes it anymore. Passing it now gives argparse's "unrecognized arguments" error.
- 🧹 `example/runGermline_ae.sh`: No longer passes `--max-softClipped`; removed it from the copied `--help` text.
### Documentation
- 📝 `README.md`: Corrected the imputation panel description. `src/variant_ref_create.sh` does produce the `...norm.fixvariantid.chrN.vcf.gz` files `germline` uses: after normalisation it sets every variant ID to `CHROM:POS:REF:ALT`, and it also writes the combined cellSNP panel.
- 📝 `README.md`: Apple Silicon Macs can use a native (`osx-arm64`) environment; `environment.yml` was checked to solve for `linux-64`, `osx-64` and `osx-arm64`.


## 🛠️ v1.4.10 -- 2026-11-09
### Installation and documentation
- 📦 Added `environment.yml` for the `monopogen` conda environment: the core tools of `MonopogenLite`, the packages of the utility scripts (`matplotlib`, `cmcrameri`, `refgenie`) and Snakemake 7.32 with `pulp<2.8` and `openpyxl` for the MetaPlaq workflows.
- 📝 `README.md`: Added an "Installation" section (environment on Linux, Intel and Apple Silicon Macs, and HPC clusters; checks; reference genome and imputation panel; updating the environment) and a "Usage" section; updated the feature list, credits and version block.


## 🛠️ v1.4.9 -- 2026-11-09
### Logging
- 🧾 `MonopogenLite.py` and `germline.py` now share one logger (`MonopogenLite`). Previously `germline.py` had its own logger with only a console handler, so `BamFilter()` and job messages never reached `--logfile`.
- 🧾 `MonopogenLite.py`: Worker processes of `preProcess` (BamFilter) and `germline` (jobs) attach the same log file; `setup_logger()` no longer attaches a log file twice.
- 🐛 `MonopogenLite.py` `log_tool_versions()`: Receives `args` and the shared logger; it read a global `args` that does not exist, so with `--verbose` the Beagle version was never logged, and it logged to a logger without handlers.
### Errors and output
- 🛑 `germline.py`: `validate_user_setting_germline()` and `check_dependencies()` stop with a clear error message instead of an `assert` traceback (asserts are also skipped with `python -O`). Missing programs are looked up with `shutil.which`, so a missing tool no longer crashes with a `CalledProcessError`.
- 🔇 "DEBUGGING" lines in `germline()` and its checks are only printed with `--debug`.
### Cleanup
- 🧹 Disabled (kept as comments while testing): `build_sample_commands()` (unused and called other functions with the wrong arguments), `read_sample_list_file()` (replaced by the BAM list building of v1.4.7) and `germline.py` `validate_sample_list_file()` (validated options MonopogenLite does not have).
- 🧹 `germline()`: Removed the preProcess settings printout that could never run; removed a duplicate `set_defaults(func=preProcess)`; fixed the "essenstial" typo in a log message.


## 🛠️ v1.4.8 -- 2026-11-09
### Options and help texts (`MonopogenLite.py`)
- 🗑️ `germline --max-softClipped`: Hidden from `--help` and ignored with a warning; it never had any effect (also not in the original Monopogen). It is still accepted so scripts that pass it keep working, and will be removed once those scripts are updated. Its short form `-m` is gone, so `-m` now only means `preProcess --max-mismatch`.
- 🔧 `preProcess --min-read-length`: Short form `-r` removed, so `-r` now only means `germline --region`.
- 🔧 `germline --out`: Now marked required (it already was in practice).
- 🐛 `preProcess`: The BAM index check now accepts both `file.bam.bai` and `file.bai`; it checked `file.bam.bai` twice.
- 📝 Help texts corrected: `--platform-library` (only sets read group fields and whether `--umi-collapse` is allowed; it does not change filtering), `preProcess --nthreads` (chromosomes filtered in parallel, not SNV calling), `germline --nthreads` (threads for Beagle and region jobs), `--region` (any order, with or without `chr`, several regions per chromosome, comment lines), `--out`, `--reference`, `--imputation-panel`, `--app-path`, `--bamFile` (typo; index conventions; the sampleID becomes the VCF sample name).
- 📝 Module docstring: lists the current options per subcommand instead of outdated ones (`--max_softClipped`, platform "Illumina, PacBio").


## 🛠️ v1.4.7 -- 2026-11-09
### Connecting preProcess and germline (`MonopogenLite.py`)
- 🔗 `germline`: Builds the per-chromosome BAM list `OUT/ListedBamsPerChr/chrN.lst` itself from the preProcess output (`<preprocess-dir>/*/Bam/*_chrN.filter.bam`) when the list does not exist yet. New option `--preprocess-dir`, defaulting to `--out`. An existing list is used as-is, with a warning when it differs from the filtered BAMs found. Every listed BAM must exist and be indexed. This replaces the need for `runBamListPerChrConstructor.sh`.
- 🐛 `germline`: The region file is now matched on chromosome name instead of line number. Chromosomes may be listed in any order, with or without `chr`, and a chromosome may have several `chromosome,start,end` regions (one job each). Previously line *N* was taken for chromosome *N*, so any other region file silently processed the wrong region.
- 🐛 `germline`: `--chromosome` accepts `1`-`22` and `X`, with or without `chr`, and gives a clear error otherwise.
- 🐛 `germline`: The imputation panel file for the chromosome is checked before any job is written.
- ✨ `germline`: `--step` is now implemented (`varScan`, `varProb`, `varPhasing`, `all`) and no longer required; the default is `all`. Previously the value was ignored and all steps always ran. `varProb` and `varPhasing` check that the output of the previous step exists.
- 🐛 `germline`: Failed jobs are now reported: job scripts use `pipefail` and exit with an error when any step fails, and germline exits with an error when any job failed. Previously a failing `bcftools` or Beagle step still ended with "All jobs submitted and run."
- 🔧 `germline`: The unphased VCF is sorted and indexed directly after variant calling (same `_sorted.vcf.gz` file names as before), so it is kept even when phasing fails.
- 🔧 `germline`: A region in which no variants were called skips Beagle with a message instead of failing the job (Beagle stops with an error on an empty VCF).
- 🔧 `germline.py` `validate_user_setting_germline()`: Blank lines and lines starting with `#` in the region file are skipped, as in the new region lookup.
- 🐛 `germline`: Beagle now gets at least one thread (`--nthreads 1` gave `nthreads=0`), and only as many region jobs run at once as the threads allow.
- 🐛 `preProcess`: No longer writes a meaningless `runGermline_study.sh` (disabled, kept as comments).
### `runGermline.sh` (v1.3.0)
- 🔁 Rewritten to run one SLURM array task per chromosome (`--array=1-23`, 23 = X), passing `--chromosome`, with all samples of a study called together. Previously it looped over samples and did not pass the required `--chromosome`, so it could not run.
- 🔧 Uses the same defaults as `runPreprocess.sh` (Rivanna paths, `PROJECT_DIR/<study>` as study folder); `--input-dir` is now optional; `--generate-array` removed; no longer passes the unused `--max-softClipped`; exits with an error when germline fails.


## 🛠️ v1.4.6 -- 2026-11-09
### UMI collapsing (`--umi-collapse`)
- 🐛 `germline.py` `BamFilter()`: Duplicates are now defined per cell: reads must share the cell barcode (`CB`), UMI, start position and strand. Previously reads from different cells that happened to share a UMI at the same position were merged, discarding independent evidence for the genotype.
- 🐛 `germline.py` `BamFilter()`: Collapsed reads are now written as soon as the reader moves past their position, so the filtered BAM stays sorted and can be indexed. Previously they were written after all reads without a UMI tag, producing an unsorted BAM that `samtools index` rejected.
- ⚡ `germline.py` `BamFilter()`: Only the reads at the current position are held in memory, instead of all UMI-tagged reads of a chromosome.
- 📊 `germline.py` `BamFilter()`: Logs how many reads were collapsed into how many molecules per chromosome, and warns when no read carried the UMI and cell barcode tags.
- 🛑 `MonopogenLite.py`: `--umi-collapse` is refused unless `--platform-library 10x`; SmartSeq2 has no UMIs and CEL-Seq2 keeps the UMI in the read name.
- 🔧 `MonopogenLite.py`: The default UMI tag when `--umi-collapse` is given without a value is now `UB` (10x CellRanger) instead of `UMI`.
- 📝 `MonopogenLite.py`: `--umi-collapse` help now states that UMI collapsing is not recommended for germline variant calling and how duplicates are defined.
- 📝 `germline.py`: Removed the outdated comment that the default UMI tag is `RX`.


## 🛠️ v1.4.5 -- 2026-11-09
### Fixes affecting genotypes
- 🐛 `germline.py` `BamFilter()`: Every filtered BAM now carries exactly one read group, with `ID` and `SM` set to the sample ID from the `--bamFile` list, and every kept read is tagged with it. Previously, BAMs without read groups were named after the BAM file (CellRanger names every BAM `possorted_genome_bam.bam`, so all samples could merge into one in `bcftools mpileup`), and upstream read groups were kept as-is (STARsolo SmartSeq2 BAMs with one read group per cell would be genotyped per cell). One filtered BAM is now always one individual.
- 🐛 `germline.py` `addChr()`: Fixed the `mv -v` command missing a space, which with `--verbose` (always used by `runPreprocess.sh`) left filtered BAMs without the `chr` prefix for BAMs whose contigs are named `1` instead of `chr1`; those samples then produced no calls. Files are now moved with `os.replace()` and indexing is checked.
- 🐛 `germline.py` `BamFilter()`: A failing `samtools index` now stops the run instead of only logging an error.
### Documentation
- 📝 `MonopogenLite.py`: `--max-mismatch` help now states the actual behaviour: reads with this many or more mismatches are removed, so the default of 3 keeps reads with at most 2 mismatches (as in the original Monopogen).


## 🛠️ v1.4.4 -- 2026-11-09
### Improvements
- ⚡ `MonopogenLite.py` `count_and_filter_reads()`: Now counts reads per chromosome (`bam.fetch(contig)`) instead of scanning the whole BAM once per chromosome, removing up to 23 full passes over each BAM during `--preProcess`.
- 🧬 `MonopogenLite.py`: Added `resolve_contig()` to detect whether a BAM uses `chr1` or `1` style contig names; a missing contig now logs a warning instead of failing.
- 📊 `MonopogenLite.py` `count_and_filter_reads()`: Added counters for skipped unmapped reads and reads without a query sequence; per-chromosome statistics are logged as one block so output from different chromosomes does not interleave.
- 🔁 `MonopogenLite.py` `preProcess()`: Moved read counting to after the parallel `BamFilter` step and disabled (commented out) the hard-coded `"chr" + chrom` quick-count blocks.
- 🐛 `MonopogenLite.py` `count_and_filter_reads()`: Mismatch count now reads `NM` and falls back to `nM` (STARsolo/CellRanger), matching `BamFilter()` in `germline.py`; reads without either tag are no longer counted as 0 mismatches but are left unjudged, so logged statistics match what `BamFilter()` keeps.


## 🛠️ v1.4.3 -- 2026-11-09
### Smaller Fixes
- 🐛 `MonopogenLite.py` `count_and_filter_reads()`: Fixed mismatch threshold to align with the original Monopogen (`val < max_mismatch`). Reads with exactly `max_mismatch` mismatches are now discarded (`>=`) rather than retained (`>`).


## 🛠️ v1.4.2 -- 2026-10-15
### Smaller Fixes
- 🐛 `MonopogenLite.py` `count_and_filter_reads()`: Fixed `TypeError: object of type 'NoneType' has no len()` crash when processing 10x ATAC-seq BAMs. Unmapped reads (which have `query_sequence = None`) are now skipped before the read-length check, mirroring the fix applied to `germline.py` `BamFilter()` in v1.4.1.
- 🐛 `MonopogenLite.py` `count_and_filter_reads()`: Added `query_sequence is None` guard for secondary/supplementary alignments that omit the sequence field.


## 🛠️ v1.4.1 -- 2026-09-21
### Smaller Fixes
- 🐛 `germline.py` `BamFilter()`: Fixed silent read-drop for alignments lacking `NM`/`nM` mismatch tags (e.g. STARsolo SmartSeq2 secondary alignments). Reads without either tag now pass the mismatch filter rather than being silently discarded.
- 🐛 `germline.py` `BamFilter()`: Added explicit skip of unmapped reads (`is_unmapped`), making the intent clear and decoupling it from the accidental `val is None` drop.
- 🐛 `germline.py` `BamFilter()`: Added `umi_tag and` guard before `s.has_tag(umi_tag)` to prevent `TypeError` when `umi_tag` is `None`.
- 📝 `MonopogenLite.py`: Corrected `--umi-collapse` help text — default tag was documented as `'RX'` but the code default is `'UMI'`; updated per-platform UMI tag guidance.
- 📝 `MonopogenLite.py`: Clarified `--platform-library` help text to distinguish 10x RNA vs ATAC and SmartSeq2 vs CEL-Seq2.
- 📝 `MonopogenLite.py`: Corrected CEL-Seq2 UMI guidance — the UMI is encoded in the read name (`BC-<barcode>_UMI-<umi>`), not a BAM tag; `--umi-collapse` should not be used for CEL-Seq2.


## 🛠️ v1.4.0 -- 2026-01-28
### Smaller Fixes
- 🐛 Fixed issues with `--preProcess`; specifically in `runPreprocess.sh` and `runPreprocess_submit_jobs.sh` to handle platform and array, as well as overall logic.
- 🔀 Released on `main` only; brought into `dev` on 2026-11-09.


## 🛠️ v1.3.9 -- 2025-10-02
### Smaller Fixes
- 🐛 Fixed issue where job-scripts were written, but not added to the `joblst` for the job-pool.


## 🛠️ v1.3.8 -- 2025-06-11
### Smaller Fixes
- 🐛 Fixed issue where sampleID and `chrom` (chromosome) was used instead of `chrom` and `args.reference`.


## 🛠️ v1.3.7 -- 2025-06-11
### Smaller Fixes
- 🐛 Fixed issue where `slurm` jobs are not submitted because of the incorrect usage of `<built-in function chr>` with the actual `chrom` (chromosome) from the reference genome path (`args.reference`).


## 🛠️ v1.3.6 -- 2025-06-11
### Smaller Fixes
- 🐛 Fixed `AttributeError` when accessing `args.impute` in `build_sample_commands()` by using `hasattr` check — ensures safe argument access even if `--impute` is not provided.


## 🛠️ v1.3.5 -- 2025-06-11
### Smaller Fixes
- 🐛 Fixed KeyError in `build_sample_commands()` by ensuring `sampleID` and `bam` keys are correctly set from the BAM list. Now compatible with `germline` job submission logic.
- 📝 Added logging regarding sammples loaded.


## 🛠️ v1.3.4 -- 2025-06-11
### Smaller Fixes
- 🐛 Refactored `read_sample_list_file()` to accept explicit arguments instead of relying on global `args`, improving modularity and testability. Fixed the `NameError: name 'args' is not defined` message.


## 🛠️ v1.3.3 -- 2025-06-10
### Smaller Fixes
- 🐛 `MonopogenLite.py`: Fixed `NameError` in `germline()` by adding missing `samples = read_sample_list_file(args.region)` before calling `build_sample_commands()`.
- ✅ Patch added: defined `read_sample_list_file()` to resolve the `NameError`. This function extracts sample IDs from the `--region` file. 


## 🛠️ v1.3.2 -- 2025-06-07
### Smaller Fixes
- 🐛 `MonopogenLite.py`: Fixed `FileNotFoundError` by ensuring log file directory is created before initializing the logger.


## 🛠️ v1.3.1 -- 2025-06-05
### Improved doc strings
- 📝 Improved doc strings in `MonopogenLite.py` for better clarity and understanding of functions.
### Smaller Fixes
- 🐛 Fixed issue with indentations. 


## 🛠️ v1.3.0 -- Major Patch -— 2025-06-05
### Major Enhancements & Refactors in `MonopogenLite.py`
- 🧱 Refactored command generation into helper functions:
- `generate_bcftools_command()`, `generate_beagle_cmd_gp()`, and `generate_beagle_cmd_gt()`.
- 📁 Created utility `prepare_output_dirs()` for consistent directory creation in both `germline()` and `preProcess()`.
- 📁 `preProcess()` now uses shared `prepare_output_dirs()` function for cleaner and more consistent output directory setup.
- 📉 Removed global dependency on `out`; now passed explicitly to improve modularity.
- 🧪 Refactored `germline()` and `preProcess()` logic by introducing two new helper functions: 
  - `build_sample_commands()` for modular command generation
  - `write_job_script()` for dynamic SLURM script creation. 
  This significantly improves clarity, maintainability, and unit test potential.
- 📝 Refactored SLURM script generation to use Python `f-strings` for dynamic version and job ID injection (e.g., `v{VERSION}` and `{jobid}`).
- 🧰 Introduced helper function `write_slurm_script()` to centralize and standardize SLURM job script creation across `germline()` and `preProcess()` workflows.
### Improved
- 🧠 **`germline.py`**: Enhanced validation error messages and traceback logging.
- 🧪 **`germline.py`**: Refactored read group header assignment: replaced float `LB=0.1` with string-based sampleID and added fallback for unknown platforms.
#### Improved Logging
- 🧾 Added `--logfile` argument to write logs to a file (default: `OUTDIR/MonopogenLite.YYYYMMDD.log`).
- 🧪 Appended log file output to console when `--verbose` is used.
- 🔧 Refactored `setup_logger()` to configure both console and file logging consistently.
- 🔊 Moved --logfile handling to the top-level `main()` function so that both germline() and preProcess() write to the same log file consistently.
- 🧪 Logged versions of key tools (`bcftools`, `beagle.jar`) at runtime when `--verbose` is enabled, enhancing reproducibility.
#### Better Error Handling
- 🛑 Replaced fragile `assert` statements with explicit validation and informative `sys.exit(1)` errors.
- 📦 Validated presence of `beagle.jar` and provided a clear error message if not found.
#### Code Quality Fixes
- 🧾 Standardized all path constructions using `os.path.join()` instead of `+ '/' +` for better reliability and cross-platform compatibility.
- 🧱 Refactored all file and directory operations to use `pathlib.Path` instead of `os.path` and string concatenation, improving cross-platform reliability and code readability. Standardized path variable naming to out_path for consistency.
- ✅ Removed unnecessary parentheses in if conditions (`if(len(record))` → if `len(record))`.
- 🧮 Replaced inefficient list comprehension with a set() for chromosome checks (in `[f"chr{n}"...]` → in `{f"chr{n}"...})`.
#### 📜 Shell Script Improvements
- 📝 All generated job scripts now include:

    ```
    #!/bin/bash
    echo "Running: $(basename $0)"
    echo "Start time: $(date)"
    ```
### Smaller Fixes
- 🐛 Fixed issue in `runGermline.sh` where double quotes would throw errors or silently misinterpret the python command.
- 🐛 **`germline.py`**: Fixed typo in `robust_get_tag()` where `tagname` was undefined.
- 🔍 **`germline.py`**: Improved logic in `BamFilter()` to safely strip `'chr'` prefix only when needed.
- 🔧 **`germline.py`**: Updated `validate_sample_list_file()` to raise `ValueError` instead of `sys.exit(1)` for better error propagation.
- 📛 **`germline.py`**: Prevented double `'chr'` prefix in `addChr()` header rewriting.


## 🛠️ v1.2.6 — 2025-06-05
### Fixed
- 🐛 Fixed `runPreprocess.sh` and `runGermline.sh` to be more flexible, including submission-scripts.
### Updated
- 🏷️ Updated file names of submission scripts.
### Added
- 🧬 Added `cellsnp_vcf_merger.py` (and associated `cellsnp_vcf_merger_submit.sh`) to merge per-sample VCF files into 1 VCF per study.

## 🛠️ v1.2.5 — 2025-06-03
### Fixed
- 🐛 **`germline.py`**: Fixed an issue where the variable `val` could be referenced before assignment in the `BamFilter` function. Now properly checks `val is not None` before comparing mismatch values.
### Added
- 🏷️ Added `CHANGELOG.md` for better tracking of changes.
### Updated
- 🏷️ Updated file names of submission scripts.

## 🧭 v1.2.4 — 2024-10-01
### Fixed
- 🔧 **`MonopogenLite.py`**: Fixed the hardcoded reference to the imputation panel.

## 📘 v1.2.3 — 2024-09-19
### Added
- 📣 **`runGermline.sh`**: Added more informative logging and output to the `runGermline` scripts.

## 🧬 v1.2.2 — 2024-09-18
### Updated
- 🏷️ Updated `germline.py` to account for `RG` header tags based on the sequencing platform (e.g. 10x, SmartSeq2, CEL-Seq2).

## 🧮 v1.2.1 — 2024-09-18
### Added
- 📊 Added a script (`compare_vcf2ref.py`) to count overlapping variants between BAM-derived inputs and resulting VCF outputs.

## 🚀 v1.2.0 — 2024-09-18
### Added **`MonopogenLite.py`**: 
- 📏 Support for minimum read length (default: 30 bp).
- 🔬 Support for specifying sequencing platform (`10x`, `smartseq2`, `celseq2`).
- 🧪 UMI collapsing support via UMI tags.

## 🧬 v1.1.0 — 2024-09-18
### Added **`MonopogenLite.py`**: 
- 🧬 Chromosome X support added for variant processing. These are `makediploidmalesX.py` and `makediploidmalesX_submit.sh`.
- 🧪 Added script to create a reference (`variant_ref_create.sh`).
- 🧪 Added script to check the reference created (`variant_ref_checker.py` and `variant_ref_checker_submit.sh`).

## 🎉 v1.0.0 — 2024-09-17
### Initial Release
- 🌱 **`MonopogenLite.py`**: Initial release of **MonopogenLite**, a lightweight fork of Monopogen focused exclusively on germline variant calling.