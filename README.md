# TB-PRISM

**TB** **P**ipeline for **R**esistance Inference and **S**pread **M**onitoring

An R pipeline for whole-genome sequencing analysis of *Mycobacterium
tuberculosis*: quality control, taxonomic read classification, mapping and
variant calling (via [MTBseq](https://github.com/ngs-fzb/MTBseq_source) and a
[Snakemake](https://snakemake.readthedocs.io/) workflow), WHO-catalogue-based
drug resistance prediction, lineage assignment, and transmission cluster
detection against a growing local database of previously sequenced samples.

Originally developed for the Israeli National Mycobacterium Reference Center.

## What it does

`run_pipeline()` runs a fixed sequence of steps for one sequencing run
(a batch of samples), each of which is skipped automatically if its output
already exists from a previous invocation:

| Step | Purpose |
|---|---|
| New sequencing run | Validate and import raw FASTQ files, build sample metadata |
| FastQC | Raw read quality control |
| Quality trimming | Trimmomatic |
| Read taxonomy | Kraken2 classification, to flag non-MTBC samples |
| MTBseq | Reference mapping and variant calling |
| Comparative analysis | Add samples to the shared cross-run comparison pool |
| Cluster detection | Tiered SNP-distance comparison against all previously sequenced samples, to find transmission clusters |
| Resistance | Snakemake variant-calling workflow + WHO catalogue-based resistance prediction |
| Write reports | Per-sample report generation |
| Cleanup | Remove large intermediate directories (configurable, see below) |

## Requirements

**R** (developed against R ≥ 4.x) with the packages listed in
[`tbprism/DESCRIPTION`](tbprism/DESCRIPTION) (`Biostrings`, `data.table`,
`dplyr`, `fs`, `logger`, `parallel`, `stringr`, `svDialogs`, `tidyr`, `tools`,
`utils`, `vcfR`, `yaml`). Install with:

```r
install.packages("remotes")
remotes::install_deps("tbprism", dependencies = TRUE)
```

**External command-line tools**, expected to be reachable either directly on
`PATH` or via `conda run -n <env>` (environment names are configured per-tool
in [`dependencies/conda_env.yaml`](dependencies/conda_env.yaml)):

- [MTBseq](https://github.com/ngs-fzb/MTBseq_source) — mapping and variant calling
- [Kraken2](https://github.com/DerrickWood/kraken2) — taxonomic classification, needs a local database
- [Trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic) — read trimming
- [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) / [MultiQC](https://multiqc.info/) — quality reporting
- [Snakemake](https://snakemake.readthedocs.io/) — orchestrates the resistance-region variant-calling workflow in `snakefiles/`, which in turn shells out to `bwa`, `samtools`, `bcftools`, `tabix`/`bgzip`, `freebayes`, and `snpeff` (with the `Mycobacterium_tuberculosis_h37rv` SnpEff database installed)

The platform this was developed and tested on is Linux. It relies on
`/dev/shm`, `system()`/POSIX shell semantics, `file.symlink()`, and
`parallel::mclapply()` (which forks — it silently drops to a single core
rather than erroring on Windows), so it will not run on Windows and has not
been tested on macOS.

**Reference data**: the H37Rv reference genome FASTA and the [WHO catalogue
of mutations associated with *M. tuberculosis* drug
resistance](https://www.who.int/publications/i/item/9789240082410)
(reformatted into the table/VCF files named under `resmut_catalg` in
`dependencies/filenames.yml` as `whotable`/`whovcf`) ship with the package
itself (`tbprism/inst/extdata/`, ~11MB total) — nothing to source or place
yourself for these two. `TB_PRISM_REFERENCE_DATA` overrides the directory
they're resolved from, if you need a newer WHO catalogue edition or a
different reference build without waiting for a new package version.

The following, by contrast, are *not* included in this repository and must
be supplied under a `master_dir` you configure (see below):

- A [Kraken2 database](https://benlangmead.github.io/aws-indexes/k2) covering
  at least genus *Mycobacterium* (path configured as `kraken_db_path` in
  [`dependencies/parameters.yml`](dependencies/parameters.yml); also prompted
  for interactively on first use, or overridden via `TB_PRISM_KRAKEN_DB` —
  see Configuration below). This one isn't bundled: real Kraken2 databases
  run from several hundred MB to tens of GB, far past "not particularly
  heavy."
- A file of resistance-associated genomic regions (`resmut_catalg$regions`)
  and a BED file referenced by `snakefiles/Snakefile`
  (`resistance_catalog/resistance_mtbseqname_50upstream.bed`).
- Empty starting points for the *local* catalog that the pipeline grows over
  time as it encounters new mutations (`resmut_catalg$localtable`,
  `resmut_catalg$localvcf`) — these can start as empty/header-only files.

## Installation

```bash
git clone <this-repo-url>
cd TB-PRISM
```

```r
remotes::install_local("tbprism", dependencies = TRUE)
```

Then set up the conda environments referenced in `dependencies/conda_env.yaml`
for whichever tools you run via `conda run` (MTBseq, MultiQC, Snakemake are
notoriously version-sensitive — pin versions that are known to work together
before relying on this in production). `envs/*.yml` has ready-made specs for
these three (`conda env create -f envs/bioconda.yml`, etc.), plus
`envs/tbprism-tools.yml` and `envs/trimmomatic.yml` for the remaining tools
(Kraken2, FastQC, bwa, samtools, bcftools, freebayes, snpeff, Trimmomatic),
which the pipeline expects directly on `PATH` rather than via `conda run` —
activate those two before running R, rather than just creating them.

## Docker

A `Dockerfile` bundles every external tool dependency (MTBseq, Kraken2,
Trimmomatic, FastQC, MultiQC, Snakemake + bwa/samtools/bcftools/freebayes/
snpeff, R itself, and the `tbprism` package) into one image, so nothing in
the sections above needs installing separately:

```bash
docker build -t tbprism .
```

The H37Rv reference genome and WHO catalogue are already in the image
(bundled with the package, see Reference data above). `master_dir`, each
sequencing run's own directory (`project_dir`), and a Kraken2 database are
real, potentially large, growing data that isn't — mount them at `docker
run` time:

```bash
docker run --rm \
  --shm-size=4g \
  -v /path/to/master_dir:/data/master_dir \
  -v /path/to/this/sequencing/run:/data/project \
  -v /path/to/kraken2_db:/data/kraken2_db \
  -e TB_PRISM_MASTER_DIR=/data/master_dir \
  -e TB_PRISM_KRAKEN_DB=/data/kraken2_db \
  tbprism \
  Rscript -e 'library(tbprism); run_pipeline(input_files_list = "input_files.txt", project_dir = "/data/project")'
```

A bind-mounted directory isn't copied into the container — the container
reads and writes the same files on the host (or network share) directly, so
`master_dir` keeps growing at its real host path exactly as it would
without Docker; nothing about it is reset or duplicated between runs.

Two things to know if you run under resource limits:

- **`--shm-size`**: Docker's default `/dev/shm` is 64MB, too small for
  staging a real Kraken2 database in RAM (`io_copy_path_to_ram()` degrades
  gracefully rather than crashing if it doesn't fit, but you lose the speed
  benefit) — size it to comfortably fit your database.
- **`--cpus`**: `parallel::detectCores()` and `nproc` are **not**
  cgroup-aware in a container — a run under `--cpus=2` still reports every
  core on the host, so `parameters.yml`'s `nc: "available"` will silently
  request far more threads than the container is actually allotted. Set
  `nc` to an explicit number matching your `--cpus` value instead.

## Configuration

All configuration lives in `dependencies/*.yml`, loaded as a single nested
list by `load_config()`:

- **`dirs.yml`** — `master_dir` is the one absolute path you must set: the
  root of your persistent, cross-run data store (reference genome, resistance
  catalogs, the comparative-analysis sample pool, and the cumulative archive
  of every resistance/kraken/cluster report ever produced). If it's still
  unset when `load_config()` runs, an interactive session is prompted for it
  once and the answer is saved to `~/.Renviron`; a non-interactive session
  (a script, cron, Docker) aborts with a message naming `TB_PRISM_MASTER_DIR`
  as what to set instead. This directory is
  shared and grows indefinitely across every pipeline run you ever execute —
  it is not per-project.
- **`parameters.yml`** — tool paths (`kraken_db_path`, prompted for and
  persisted the same way as `master_dir` above if unset or not a real,
  already-built Kraken2 database — `TB_PRISM_KRAKEN_DB` is the equivalent
  override), thresholds, and update/inclusion policies for how the pipeline
  should handle samples that
  disagree with previous results (`skip` / `replace` / `quit` /
  `ask_user`/`ask_user_all`/`ask_user_onebyone`, depending on the setting).
  Note that any policy set to `ask_user` makes that step interactive, which
  will hang if the pipeline is invoked from an unattended batch job/scheduler
  — set those to a non-interactive value for production/automated use.

Four environment variables let a fresh clone be pointed at your own
machine-specific paths without editing the tracked YAML files:

| Variable | Overrides | Falls back to |
|---|---|---|
| `TB_PRISM_DIR` | the pipeline installation location (`pipeline_dir`) | the installed package location |
| `TB_PRISM_MASTER_DIR` | `dirs.yml`'s `master_dir` | the value in `dirs.yml` |
| `TB_PRISM_KRAKEN_DB` | `parameters.yml`'s `kraken_db_path` | the value in `parameters.yml` |
| `TB_PRISM_CONDA_BIN` | the `conda` executable used to run MTBseq/kraken2/snakemake | `conda` on `PATH` |

`TB_PRISM_CONDA_BIN` is worth setting if you run into `conda` commands
failing under RStudio Server: it often doesn't source the shell startup
files that `conda init` adds `PATH` to, so a bare `conda` on `PATH` isn't
found even though it works fine from a terminal. Point this at the full
path to your `conda` binary (e.g. `~/miniconda3/bin/conda`) to work around
that.

MTBseq's own quality-filter parameters (`cf4_cr4_fr75_ph4` etc., visible in
`dependencies/MTBseq_steps.tsv` / `filename_patterns.yml`) are baked into
several filename-matching patterns the pipeline relies on to find MTBseq's
output. If you run a different MTBseq version or configure it with different
filter parameters, update those patterns to match, or file-matching will
silently fail to find your output files.

## Usage

```r
library(tbprism)

Sys.setenv(TB_PRISM_DIR = "/path/to/TB-PRISM")

run_pipeline(
  input_files_list = "input_files.txt",  # one FASTQ path per line, or a fastq path itself
  project_dir       = "/path/to/this/sequencing/run"
)
```

Each step can also be invoked individually (`step_fastqc()`,
`step_resistance()`, etc.) — see `?run_pipeline` and the individual step
docs for details.

## License

GPL-3. See [`LICENSE`](LICENSE).
