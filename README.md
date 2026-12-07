# TB-PRISM

**TB** **P**ipeline for **R**esistance **I**nference and **S**pread **M**onitoring

An R pipeline for whole-genome sequencing analysis of *Mycobacterium
tuberculosis*: quality control, taxonomic read classification, mapping and
variant calling (via [MTBseq](https://github.com/ngs-fzb/MTBseq_source) and a
[Snakemake](https://snakemake.readthedocs.io/) workflow), WHO-catalogue-based
drug resistance prediction, lineage assignment, and transmission cluster
detection against a growing local database of previously sequenced samples.

Originally developed for the Israeli National Mycobacterium Reference Center.

## What it does

A run of TB-PRISM analyses one sequencing run (a batch of samples) in a
fixed sequence of steps. A step whose output already exists from an earlier
attempt is skipped, so running the same command again continues an
interrupted run.

| Step (`--steps` name) | Purpose |
|---|---|
| New sequencing run (`new_seqrun`) | Validate and import raw FASTQ files, build sample metadata |
| FastQC (`fastqc`) | Raw read quality control (FastQC, MultiQC) |
| Quality trimming (`quality_trim`) | Trimmomatic |
| Read taxonomy (`read_taxonomy`) | Kraken2 classification, to flag samples that aren't *M. tuberculosis* complex |
| Mapping (`map`) | Filter samples by the QC and taxonomy cutoffs, then map the reads to the H37Rv reference genome (bwa) |
| MTBseq (`mtbseq`) | Variant calling, coverage statistics and lineage (MTBseq) |
| Comparative analysis (`comparative_analysis`) | Add the samples to the shared, cross-run comparison pool |
| Cluster detection (`cluster_detection`) | Tiered SNP-distance comparison against all previously sequenced samples, to find transmission clusters |
| Resistance (`resistance`) | Snakemake variant-calling workflow in resistance regions + WHO catalogue-based resistance prediction |
| Write reports (`write_reports`) | One report per sample |
| Cleanup (`delete_temp_dirs`) | Remove large intermediate directories (BAM files, trimmed reads, ...) |

Two more steps are **stand-alone**. They are not part of a normal run, work
on the samples already stored in `master_dir`, and run only when asked
for:

| Stand-alone step | Purpose |
|---|---|
| `build_mst` | SNP-distance matrix and minimum spanning tree for samples you choose, e.g. a suspected outbreak |
| `remove_sample` | Remove samples from all the shared, cross-run data |

See [Examples](#examples) for how to run each of these.

## The master directory (`master_dir`)

TB-PRISM keeps all its data in one directory, `master_dir`. Every
sequencing batch you analyse is stored there, and every new batch is
compared with all the batches before it, so `master_dir` is in effect your
lab's TB database. It is used by every run, grows with every batch, and
should be backed up. Use one `master_dir` for all your data; a second one is
a separate database that knows nothing about the first.

`master_dir` is organised in a fixed layout, which TB-PRISM creates and
maintains itself; don't rename or move what's inside:

```
master_dir/
├── seqruns/                        one project directory per sequencing batch
│   ├── batch_0001/
│   │   ├── input_files.txt         the batch's raw FASTQ files, one path per line (you write this)
│   │   ├── sample_info.tsv         sample metadata
│   │   ├── Fastqfiles/             links to (or copies of) the raw FASTQ files
│   │   ├── FastQC/                 read quality (FastQC, MultiQC)
│   │   ├── Trimmed/*               trimmed reads
│   │   ├── Read_taxonomy/          Kraken2 results
│   │   ├── Bam/*  GATK_Bam/*       reads mapped to H37Rv
│   │   ├── Mpileup/*  Position_Tables/  Called/  Statistics/  Classification/
│   │   │                           MTBseq: variants, coverage, lineage
│   │   ├── res_region_variants/  snakemake_logs/*
│   │   │                           variants in the resistance regions
│   │   ├── Resistance/             resistance results
│   │   ├── Clusters/               this batch's transmission clusters
│   │   ├── Reports/                one report per sample
│   │   └── TB-PRISM_<user>.log     the run's log
│   ├── batch_0002/
│   └── ...
├── Comparative_analysis/           all samples so far, compared at each screening level
│   ├── SampleID_ALL                every sample in the comparison
│   ├── draft_lineage/  draft_300SNPs/  draft_3500SNPs/  draft_30kSNPs/  draft_150kSNPs/
│   ├── full_genome/
│   └── Clusters/                   transmission clusters across all batches
├── Resistance/                     archive of every sample's resistance report
├── resistance_catalog/             local mutation catalog: mutations seen in your samples
├── Taxa_summary_all/               Kraken2 results of every sample
└── Sample_directory/
    └── sample_directory.tsv        index of every sample ever analysed, and which batch it came from
```

`*` Large intermediate directories, deleted by the cleanup step
(`delete_temp_dirs`) once the run is done.

Each batch's project directory must be in `master_dir/seqruns/` (exactly
two levels below `master_dir`): the resistance step finds the catalog by a
relative path that assumes this. You choose the batch's name; the directory
is created on the batch's first run. The shared directories (everything
except `seqruns/`) are created by the first run that needs them.

TB-PRISM is told where `master_dir` is with the `TB_PRISM_MASTER_DIR`
environment variable (see [Configuration](#configuration)). With Docker
it is mounted into the container, as described below.

### Sharing `master_dir` with a group

To let a whole group read and write the database, put `master_dir` in a
directory that is shared through that group, i.e. one that belongs to the
group and has the setgid bit (`drwxrwsr-x`), for example
`/data/sharedfolder` with group `users`. TB-PRISM then makes everything it
creates in `master_dir` belong to that group, and gives the group the same
permissions as the owner: read, write and execute (enter) on directories,
read and write on files. This works with and without Docker, and whatever
the umask of the session that runs it (e.g. RStudio Server's `022`): when
`master_dir` has the setgid bit, the run turns on group write for
everything it and its tools create.

A new `master_dir` created inside such a directory is set up this way
automatically. To set up an existing one, once (`users` is the group):

```bash
sudo chgrp -R users /path/to/master_dir
sudo chmod -R g+rwX /path/to/master_dir                         # group gets the owner's permissions
sudo find /path/to/master_dir -type d -exec chmod g+s {} +      # new files get the group
```

## Installation

There are two ways to install TB-PRISM. **Docker is the easier way and the
one we recommend.** The image contains R, the `tbprism` package and every
external tool (MTBseq, Kraken2, Trimmomatic, FastQC, MultiQC, Snakemake,
bwa, samtools, bcftools, freebayes, SnpEff), at versions that are pinned and
tested together (see [`docs/TOOLS.md`](docs/TOOLS.md)). You only need Docker
itself. Installing without Docker means setting up two conda environments
yourself, with the same tool versions; use it if you can't run Docker.

Either way, TB-PRISM runs on **Linux** only (see
[Known limitations](#known-limitations)).

### Download a Kraken2 database (needed for both options)

The Kraken2 database is **not included** in this repository or in the
Docker image, because it is several to tens of GB. Download a pre-built one
separately from the Kraken2 index collection:

**https://benlangmead.github.io/aws-indexes/k2**

Any database built from RefSeq bacterial genomes works, since it must
cover genus *Mycobacterium* and the *M. tuberculosis* complex. The
**Standard-8** database (capped at 8 GB) is a good default for a machine
with limited memory; the full **Standard** database is more sensitive but
needs much more RAM. Copy the download link of the version you want from
that page, then:

```bash
mkdir -p /path/to/kraken2_db
cd /path/to/kraken2_db
wget https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08gb_<date>.tar.gz
tar -xzf k2_standard_08gb_<date>.tar.gz
ls hash.k2d opts.k2d taxo.k2d   # these three files must be there
```

Tell TB-PRISM where it is with the `TB_PRISM_KRAKEN_DB` environment variable
(or `kraken_db_path` in `dependencies/parameters.yml`). An interactive
session that has neither is asked for the path once, and the answer is
saved to `~/.Renviron`.

### Option 1: Docker (recommended)

**Requirements:** Linux, [Docker](https://docs.docker.com/engine/install/)
(with permission to run it: membership of the `docker` group, or `sudo`),
about 8 GB of disk space for the image, and the Kraken2 database
[above](#download-a-kraken2-database-needed-for-both-options).

**1. Build the image** (once, and again after updating the repository):

```bash
git clone https://github.com/Mor-Rubinsteinn/TB-PRISM.git
cd TB-PRISM
docker build -t tbprism:dev .
```

**2. Check it works:**

```bash
docker run --rm -i --user "$(id -u):$(id -g)" tbprism:dev tbprism --help
docker run --rm -i --user "$(id -u):$(id -g)" tbprism:dev bash -c '$TB_PRISM_DIR/scripts/docker_smoke_test.sh'
```

The smoke test runs the resistance-calling toolchain on the bundled demo
data (see [Quickstart](#quickstart-validating-your-resistance-calling-toolchain)).
`--user` runs these as you: the container never runs as root (see
[Who owns the files](#option-1-docker-recommended) below), and these two
commands have no `master_dir` to take the user from.

**3. Run the pipeline.** The H37Rv reference genome and the WHO catalogue
are already in the image. Three things are not: `master_dir` (see
[The master directory](#the-master-directory-master_dir)), the Kraken2
database, and the directory your raw FASTQ files are in. A container can
only see the host directories that are mounted into it with `-v`, so mount
these three when you start it:

```bash
MASTER_DIR=/path/to/master_dir       # real host path
RUN_NAME=my_sequencing_run           # becomes $MASTER_DIR/seqruns/$RUN_NAME
PROJECT_DIR="$MASTER_DIR/seqruns/$RUN_NAME"
FASTQ_DIR=/path/to/raw/fastq_files   # the directory your raw FASTQ files are in
KRAKEN_DB=/path/to/kraken2_db

# Create the run's project directory, and list the run's FASTQ files in it,
# one full path per line
mkdir -p "$PROJECT_DIR"
ls -1 "$FASTQ_DIR"/*.f*q* > "$PROJECT_DIR/input_files.txt"

docker run --rm -i \
  --shm-size=100g \
  -v "$MASTER_DIR":"$MASTER_DIR" \
  -v "$FASTQ_DIR":"$FASTQ_DIR":ro \
  -v "$KRAKEN_DB":"$KRAKEN_DB" \
  -e TB_PRISM_MASTER_DIR="$MASTER_DIR" \
  -e TB_PRISM_KRAKEN_DB="$KRAKEN_DB" \
  -e TB_PRISM_USER="$(whoami)" \
  tbprism:dev \
  tbprism --project-dir "$PROJECT_DIR" --input-files "$PROJECT_DIR/input_files.txt"
```

`input_files.txt` must list every FASTQ file of the run (R1 and R2 of each
sample) and nothing else, so check it before running. If the directory
holds other files, or the run's files are in several directories, edit the
list or write it by hand. Keep it in `$PROJECT_DIR`: it is inside the mounted
`master_dir`, so the container can read it.

Anything after the image name (`tbprism:dev`) is the command run inside the
container, so every `-v`/`-e` option goes before it. Settings are
changed the same way as without Docker, by adding `--set`/`--config` to the
`tbprism` command (see [Changing settings for one run](#changing-settings-for-one-run)).
A `--config` file must be in a mounted directory, e.g. under `$PROJECT_DIR`.
The [user manual](docs/MANUAL.md) has more examples.

Things to know about running in Docker:

- **Mount every path at the same location inside the container as on the
  host** (`-v /real/host/path:/real/host/path`, not an aliased path like
  `/data/master_dir`), for two reasons:
  - The container can't see anything outside what you mount, including the
    raw-FASTQ directory your `input_files_list` refers to, or the target
    of a symlink pointing outside a mounted directory. Mounting at the same
    path means paths already written down (in `input_files_list`, in a
    symlink) work without editing.
  - `project_dir` and other paths are recorded as given in cumulative,
    cross-run files (`Sample_directory/sample_directory.tsv`,
    `Taxa_summary_all/Taxa_summary_all.tsv`'s `dir` column, ...). An alias
    like `/data/project`, not the real path, would be recorded for good.
- **Don't mount `project_dir` separately.** It must be a subdirectory of
  `master_dir/seqruns/` (exactly two levels below `master_dir`), like every
  other project: the resistance step finds `master_dir`'s resistance catalog
  by a relative path that assumes that depth. Since `master_dir` is mounted,
  `project_dir` is already visible inside it.
- **Who owns the files.** The container never runs as root. It runs the
  pipeline as the owner of `master_dir` (the directory given in
  `TB_PRISM_MASTER_DIR`), and gives new files `master_dir`'s group. If it
  can't find a user other than root (no `master_dir` given, or a
  `master_dir` that belongs to root), it stops with a message saying what
  to pass, without running anything. New directories are
  `rwxrwxr-x` and new files `rw-rw-r--`, so other members of that group can
  write to them too. To share `master_dir` with a group, see
  [Sharing `master_dir` with a group](#sharing-master_dir-with-a-group).

  To run as a different user or group, pass `-e TB_PRISM_UID=<uid>` and/or
  `-e TB_PRISM_GID=<gid>`, or `docker run --user <uid>:<gid>`. Root only
  with `-e TB_PRISM_UID=0`, if you really need it.
  `-e TB_PRISM_USER="$(whoami)"` names the user inside the container, so the
  run's log is `TB-PRISM_<you>.log`, as outside Docker. Set
  `-e TB_PRISM_UMASK=0022` if you don't want group write permission.

  Directories that older images created as root stay root's, and runs as
  you can't write to them: give them back with
  `sudo chown -R "$(id -u):$(id -g)" "$MASTER_DIR"`.
- **`-i`** keeps the container connected to your terminal, so you can
  answer the pipeline's questions (e.g. which samples to take when some fail
  QC, or the confirmation of `remove_sample`). Without it, nobody can
  answer, and each question falls back to its non-interactive default (see
  the [manual](docs/MANUAL.md#6-unattended-runs)). Leave it out for
  unattended runs, e.g. from cron.
- **`:ro`** mounts the FASTQ directory read-only, since the pipeline never
  changes raw data.
- A mounted directory isn't copied: the container reads and writes the host
  files directly, so `master_dir` keeps growing at its real path exactly as
  it would without Docker.
- **`--shm-size`**: Docker's default `/dev/shm` is 64 MB, far too small to
  load a Kraken2 database into RAM. The pipeline still works without it
  (`io_copy_path_to_ram()` falls back), just slower. Set it well above the
  database's size (`du -sh /path/to/kraken2_db`).
- **`--cpus`**: `parallel::detectCores()` and `nproc` don't see a container's
  CPU limit, so `nc: "available"` in `parameters.yml` would ask for every
  core on the host. When you limit CPUs, also pass a matching
  `--set nc=<number>`.

### Option 2: Install without Docker

**Requirements**

- **Linux.** The pipeline relies on `/dev/shm`, `system()`/POSIX shell
  semantics, `file.symlink()`, and `parallel::mclapply()` (which forks, and
  silently drops to a single core on Windows). It will not run on Windows
  and has not been tested on macOS.
- **conda with mamba** (e.g. [Miniforge](https://github.com/conda-forge/miniforge)).
  Use `mamba`: conda's own solver can take hours on these environments.
- **A Kraken2 database**, downloaded as described
  [above](#download-a-kraken2-database-needed-for-both-options), unless you
  run without Kraken2 (`--set read_taxonomy_policy=skip`).

Everything else comes in two conda environments, with the versions pinned
to the ones in the Docker image (see [`docs/TOOLS.md`](docs/TOOLS.md)):

- [`envs/tbprism-tools.yml`](envs/tbprism-tools.yml): R and every R package
  TB-PRISM uses, plus Kraken2, FastQC, Trimmomatic, MultiQC, Snakemake, bwa,
  samtools, bcftools, freebayes, htslib and SnpEff. Nothing is compiled.
- [`envs/bioconda.yml`](envs/bioconda.yml): MTBseq, in its own environment
  because it needs older samtools, bwa and Java than the rest. The pipeline
  runs it with `conda run -n bioconda`.

**Steps**

```bash
git clone https://github.com/Mor-Rubinsteinn/TB-PRISM.git
cd TB-PRISM
```

```bash
mamba env create -f envs/tbprism-tools.yml
mamba env create -f envs/bioconda.yml
```

```bash
conda activate tbprism-tools
```

```bash
snpEff download -v Mycobacterium_tuberculosis_h37rv
```

```bash
R CMD INSTALL tbprism
```

`snpEff download` fetches the SnpEff genome database, which isn't part of
the conda package. Activate `tbprism-tools` before every run: the pipeline
expects its tools on `PATH`.

To use the `tbprism` command from a shell, put it on your `PATH`:

```bash
ln -s "$(Rscript -e 'cat(system.file("bin", "tbprism", package = "tbprism"))')" ~/bin/tbprism
```

[`dependencies/conda_env.yaml`](dependencies/conda_env.yaml) names the
environment each of MTBseq, MultiQC and Snakemake runs in. MultiQC and
Snakemake are named `multiqc` and `snakemake` there, as in the Docker image;
when no environment of that name exists, the pipeline runs them from
`PATH`, that is, from `tbprism-tools`. Set `TB_PRISM_CONDA_BIN` if `conda`
isn't found when the pipeline runs (see [Configuration](#configuration)).

### What's already included

You don't need to download or place any of the following yourself:

- **The H37Rv reference genome** FASTA ships inside the package
  (`tbprism/inst/extdata/`; the canonical copy is in `reference_data/`,
  ~4.4 MB). `TB_PRISM_REFERENCE_DATA` overrides the directory it's read from,
  if you need a different reference build.
- **The resistance catalog**: the [WHO catalogue of mutations associated with
  *M. tuberculosis* drug resistance](https://www.who.int/publications/i/item/9789240082410),
  reformatted into the table/VCF files named under `resmut_catalg` in
  `dependencies/filenames.yml` (`whotable`/`whovcf`), the genomic regions it
  applies to (`regions`), and the matching BED file the Snakefile's
  `bed_intersection` rule filters against (`bedfile`). These ship in
  `dependencies/resistance_catalog/` (~6.5 MB). The *local* mutation catalog
  files under `master_dir` (`localtable`, `localvcf`) are created empty on
  first use and grow over time.
- **Comparative-analysis reference data**, in `dependencies/draft_genomes/`
  (~1.6 MB): for each level of the tiered screening (lineage-informative
  positions, increasingly large SNP subsets, then the full genome), a
  `SNP_positions_<level>.tab` list of genomic positions and a matching
  `<reference_name>.fasta`/`_genes.txt` reference pair for MTBseq, all named
  in `dependencies/draft_table.tsv`. Each reference pair is copied into
  MTBseq's own `var/ref/` directory the first time that level is used, so
  without Docker MTBseq's installation directory must be writable at that
  point (the Docker image does this at build time).

## Configuration

All configuration lives in `dependencies/*.yml`, loaded as a single nested
list by `load_config()`:

- **`dirs.yml`** — `master_dir` (see
  [The master directory](#the-master-directory-master_dir)) is the one
  absolute path you must set, and the names of the directories inside it.
  If `master_dir` is still unset when `load_config()` runs, an interactive
  session is prompted for it once and the answer is saved to `~/.Renviron`;
  a non-interactive session (a script, cron, Docker) aborts with a message
  naming `TB_PRISM_MASTER_DIR` as what to set instead.
- **`parameters.yml`** — tool paths (`kraken_db_path`, prompted for and
  persisted the same way as `master_dir` above if unset or not a real,
  already-built Kraken2 database — `TB_PRISM_KRAKEN_DB` is the equivalent
  override), thresholds, and update/inclusion policies for how the pipeline
  should handle samples that
  disagree with previous results (`skip` / `replace` / `quit` /
  `ask_user`/`ask_user_all`/`ask_user_onebyone`, depending on the setting).
  A policy set to `ask_user` asks during the run. When nobody can answer
  (an unattended job, or `docker run` without `-i`), the run goes on with a
  safe default answer and says so in the log; see
  [Unattended runs](docs/MANUAL.md#6-unattended-runs) for each question's
  default. To decide them yourself, set the policies before the run.

Four environment variables let a fresh clone be pointed at your own
machine-specific paths without editing the tracked YAML files:

| Variable | Overrides | Falls back to |
|---|---|---|
| `TB_PRISM_DIR` | the pipeline installation location (`pipeline_dir`) | the installed package location |
| `TB_PRISM_MASTER_DIR` | `dirs.yml`'s `master_dir` | the value in `dirs.yml` |
| `TB_PRISM_KRAKEN_DB` | `parameters.yml`'s `kraken_db_path` | the value in `parameters.yml` |
| `TB_PRISM_CONDA_BIN` | the `conda` executable used to run MTBseq/kraken2/snakemake | `conda` on `PATH` |

R reads `~/.Renviron` every time it starts, and a value there replaces the
same variable set in the shell. Since the first-run prompts save their
answers to `~/.Renviron`, change these paths there, not with `export`. For
one run, `--set dirs.master_dir=...` or `--set kraken_db_path=...` wins over
both (see [Changing settings for one run](#changing-settings-for-one-run)).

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

The [user manual](docs/MANUAL.md) walks through a first run, preparing the
input files, running parts of the pipeline, unattended runs, changing
settings, and the outputs, with examples.

### From the command line

```bash
RUN=/path/to/master_dir/seqruns/my_run
mkdir -p "$RUN"
ls -1 /path/to/raw/fastq_files/*.f*q* > "$RUN/input_files.txt"
tbprism --project-dir "$RUN" --input-files "$RUN/input_files.txt"
```

`input_files.txt` lists the run's raw FASTQ files, one full path per line;
check it lists every FASTQ file of the run and nothing else. `--steps`
picks steps or step groups (`tbprism --list-steps` lists them), and
`tbprism --help` shows every option. See [Examples](#examples) for the
common tasks, with and without Docker. The command is on `PATH` in the Docker
image; without Docker, run `bin/tbprism` from the repository or link it onto
your `PATH` (see [Option 2](#option-2-install-without-docker)).

### From R

```r
library(tbprism)

run_pipeline(
  input_files_list = "input_files.txt",  # one FASTQ path per line, or FASTQ paths themselves
  project_dir      = "/path/to/master_dir/seqruns/my_run"
)
```

In R, a relative `input_files_list` is looked up in `project_dir` (the
default is `project_dir/input_files.txt`). On the command line, relative
paths are relative to where you run the command, as usual.

Set `TB_PRISM_DIR` to the repository checkout
(`Sys.setenv(TB_PRISM_DIR = "/path/to/TB-PRISM")`) to use its
`dependencies/` and `snakefiles/` instead of the installed package's copies.
Each step can also be called on its own (`step_fastqc()`,
`step_resistance()`, etc.); see `?run_pipeline` and the step help pages.

### Changing settings for one run

Any setting in `dependencies/*.yml` can be changed for a single run without
editing the YAML files, which every other run also reads. On the command
line, use `--set KEY=VALUE` (repeat it for several settings). `KEY` is the
setting's dotted path, starting with the file name; for `parameters.yml`
the `parameters.` part can be left out:

```bash
tbprism -p /path/to/run \
  --set cutoffs.min_cover=30 \
  --set cutoffs.mtbseq.kraken.genus.Mycobacterium=85 \
  --set mtb_include_policy=takeall \
  --set delete_temp_dirs_policy=auto_confirm
```

To change several settings at once, put them in a small YAML file laid out
like the `dependencies/*.yml` files and pass it with `--config` (either
with the file names as the top level, or with `parameters.yml`'s keys
directly):

```yaml
# my_run.yml
cutoffs:
  min_cover: 30
mtb_include_policy: takeall
```

```bash
tbprism -p /path/to/run --config my_run.yml --set nc=16
```

`--config` and `--set` can be mixed and repeated; later ones win. From R,
pass the same things as `run_pipeline(..., config_overrides = c("cutoffs.min_cover=30", "my_run.yml"))`,
or a nested list.

- Only settings that already exist can be changed, so a misspelled key is an
  error (listing the keys that do exist there) rather than being silently
  ignored. Policy settings are checked against their allowed values.
- Values are read as YAML: `30`, `1.5e+08`, `TRUE` and `null` mean what they
  would in the YAML files. Text settings stay text (`report_2line=no` is
  the word "no"). List settings take commas: `top_taxa.taxonnames=genus,species`.
- `tbprism --show-config [KEY] [--set ...]` prints the settings a run would
  use, or one section of them, and exits — handy for finding a key's path or
  checking an override.
- Every override is written to the run's log, and the full set of settings
  the run used is saved in the project directory as
  `TB-PRISM_config_<date>_<time>.yml`.
- Settings that decide what is stored in `master_dir` (QC and coverage
  cutoffs, trimming, inclusion and update policies, the resistance catalog
  settings, paths) are logged as warnings when overridden: `master_dir` is
  shared across runs, so changing them for one run mixes results produced
  under different settings there.
- An override of `dirs.master_dir` or `parameters.kraken_db_path` takes
  precedence over `TB_PRISM_MASTER_DIR`/`TB_PRISM_KRAKEN_DB`.

#### Settings you can change

Every setting you can change, with its default and what it affects. Keys are
as used with `--set`: `parameters.yml` settings need no prefix, the others
start with their file name (`resistance.`, `drugs.`, `conda_env.`, `dirs.`).
`tbprism --show-config` prints the current values. The
[manual](docs/MANUAL.md#8-settings-reference) explains each option in more
detail.

**Resources and input**

| Setting | Default | What it does |
|---|---|---|
| `nc` | `available` | Cores to use: a number, or `available` for all of them |
| `import_mode` | `symlink` | `symlink`: link the raw FASTQ files (saves space). `copy`: copy them (use when the originals may move) |
| `kraken_db_path` | placeholder | The Kraken2 database; usually set with `TB_PRISM_KRAKEN_DB` |
| `kraken_db_load` | `memory_map` | `memory_map`: load the database into memory once and share it between samples (faster, needs RAM as large as the database). `disk`: read it from disk for every sample |
| `dirs.master_dir` | placeholder | The master directory; usually set with `TB_PRISM_MASTER_DIR` |

**Turning steps off**

| Setting | Default | What it does |
|---|---|---|
| `quality_trim_policy` | `run` | `run`: trim with Trimmomatic. `skip`: no trimming; later steps use the raw reads |
| `read_taxonomy_policy` | `run` | `run`: classify reads with Kraken2 and flag samples that are not mostly *M. tuberculosis* complex. `skip`: no Kraken2 and no database needed; the species is reported as "Not checked (Kraken2 skipped)" |

**Quality control and taxonomy cutoffs**

| Setting | Default | What it does |
|---|---|---|
| `cutoffs.mtbseq.fastqc.nbase` | `1.5e+08` | Minimum total bases per sample |
| `cutoffs.mtbseq.fastqc.mingc`, `.maxgc` | `63`, `67` | Accepted GC content range, in % |
| `cutoffs.mtbseq.kraken.genus.Mycobacterium` | `90` | Minimum % of reads classified as *Mycobacterium* |
| `cutoffs.mtbseq.kraken.species-complex.Mycobacterium tuberculosis complex` | `90` | Minimum % of reads classified as *M. tuberculosis* complex |
| `cutoffs.min_cover` | `25` | Minimum coverage depth to join the comparative analysis |
| `cutoffs.kraken_compare.percentage_diff` | `2` | Percentage points a sample's Kraken2 result may differ from an earlier run's before it counts as changed |
| `cutoffs.kraken_compare.max_percentge` | `1` | Taxa below this % in both runs are ignored in that comparison |
| `top_taxa.taxonnames`, `.taxonsymbols`, `.ntop` | genus, species-complex, species, sub-species; `G, G1, S, S1`; `2` | Taxonomic levels in the taxonomy summary, Kraken2's codes for them, and how many top taxa per level to list |

**Trimming**

| Setting | Default | What it does |
|---|---|---|
| `trim_param.HEADCROP` | `17` | Bases removed from the start of each read |
| `trim_param.SLIDINGWINDOW_Window_length` | `4` | Sliding-window size, in bases |
| `trim_param.SLIDINGWINDOW_quality_cutoff` | `15` | A read is cut where the window's average quality falls below this |
| `trim_param.MINLEN` | `50` | Reads shorter than this after trimming are dropped |

**Decisions: what to do when the pipeline meets a choice.** `ask_user` asks
during the run; with nobody to answer, the run uses a safe default and says
so in the log ([Unattended runs](docs/MANUAL.md#6-unattended-runs)).

| Setting | Default | Options |
|---|---|---|
| `mtb_include_policy` | `ask_user` | Samples failing the QC or species cutoffs: `skip` (leave them out of mapping and later steps), `takeall` (analyse them), `quit`, `ask_user` |
| `comparative_analysis_include_policy` | `ask_user` | Samples below `cutoffs.min_cover`: `skip` (leave them out of clusters and trees), `takeall`, `quit`, `ask_user` |
| `already_in_ca` | `ask_user` | Sample already in the comparative analysis from an earlier run: `skip` (keep the earlier data), `replace` (use this run's), `ask_user` (no answer replaces) |
| `update_policy.resistance` | `ask_user` | Resistance result differs from the one in `master_dir`: `skip` (keep stored), `replace`, `quit`, `ask_user`. The run's own report always has this run's result |
| `update_policy.kraken` | `skip` | The same for Kraken2 results |
| `delete_temp_dirs_policy` | `ask_user` | The large intermediate directories at the end of a run: `ask_user` (list and ask), `auto_confirm` (delete), `skip` (keep) |
| `keep_NTM_trimmed` | `TRUE` | When deleting them, keep the trimmed reads of non-*M. tuberculosis* complex samples: `TRUE`, `FALSE`, `ask_user` |
| `mst_runtime_warning_minutes` | `180` | `build_mst`: estimated minutes above which it asks before a full-genome comparison; `null` never asks |

**Reports** (these change only the sample report; the `Resistance/` report and table always list every mutation)

| Setting | Default | Options |
|---|---|---|
| `report_res_mutations.first_line_mutations` | `no_synonymous` | Mutations listed for first-line drugs: `status` (none, prediction only), `high` (+ high probability of resistance, WHO grades 1-2), `high_unknown` (+ grade 3), `no_synonymous` (all but synonymous), `all` |
| `report_res_mutations.second_line_mutations` | `no_synonymous` | The same for second-line drugs |
| `report_res_mutations.report_2line` | `yes` | Report second-line drugs: `yes`, `no`, `high_1line` (only when first-line resistance is likely) |
| `seqdate` | `seqfile_date` | Sequencing date in the report: `seqfile_date` (date of the FASTQ file), `skip` (blank), `ask_user` |
| `seqplatform` | `skip` | Sequencing platform: `skip` (blank), `ask_user` |
| `seqrun` | `origdirname` | Run name: `origdirname` (name of the FASTQ files' directory), `skip` (blank), `ask_user` |

**Other settings**

| Setting | Default | What it does |
|---|---|---|
| `max_backups.dir_size` | `3000000` | Old versions of the shared tables in `master_dir` are kept as dated backups; the oldest are deleted once a table's backups pass this many bytes |
| `is_BCG.*` | | Primer positions and thresholds for recognising BCG strains; change only if you know the method |
| `resistance.res_catalog` | `WHO-UCN-TB-2023.5` | The catalog name written in the reports; it doesn't select the catalog (the files are in `dependencies/resistance_catalog/`) |
| `resistance.LoF_grade2.*` | | Variant effects counted as loss of function, and the genes (with their drugs) in which they are graded "2) Assoc w R - Interim" |
| `resistance.highlevel_res.*` | | Mutations reported as high-level resistance |
| `drugs.first_line.*`, `drugs.second_line.*` | | The drugs reported, by code and name |
| `conda_env.mtbseq`, `.multiqc`, `.snakemake` | `bioconda`, `multiqc`, `snakemake` | The conda environments these tools run in; when none of that name exists, the tool runs from `PATH` |

The rest of `dirs.yml`, `filenames.yml` and `filename_patterns.yml` holds
directory and file names. Changing them for one run would leave results where
later runs don't look, so leave them alone.

## Examples

Each example is shown without Docker (`tbprism`) and with Docker
(`tbprism-docker`). Both take exactly the same options.

**Setup for the Docker examples.** Typing the `docker run` mounts every time
is tedious, so define a shell function once (put it in `~/.bashrc`), with
the three paths at the top changed to yours:

```bash
tbprism-docker() {
  local master=/data/tb/master_dir                # your master_dir
  local kraken=/data/kraken2/k2_standard_08gb     # your Kraken2 database
  local fastq=/data/sequencer                     # where your raw FASTQ files are
  # Also mount the current directory, so relative paths (an ID list, an
  # output directory) work as they do without Docker.
  local here=(-v "$PWD":"$PWD")
  case "$PWD/" in "$master"/*|"$kraken"/*|"$fastq"/*) here=() ;; esac
  docker run --rm -i --shm-size=100g \
    -v "$master":"$master" \
    -v "$kraken":"$kraken" \
    -v "$fastq":"$fastq":ro \
    "${here[@]}" -w "$PWD" \
    -e TB_PRISM_MASTER_DIR="$master" -e TB_PRISM_KRAKEN_DB="$kraken" \
    -e TB_PRISM_USER="$(whoami)" \
    tbprism:dev tbprism "$@"
}
```

Without Docker, set `TB_PRISM_MASTER_DIR` and `TB_PRISM_KRAKEN_DB` in
`~/.Renviron` instead (see [Configuration](#configuration)).

### 1. Run the full pipeline on a new sequencing batch

Create the batch's project directory in `master_dir/seqruns/` and list its
FASTQ files in it:

```bash
RUN=/data/tb/master_dir/seqruns/batch_0009
mkdir -p "$RUN"
ls -1 /data/sequencer/batch_0009/*.f*q* > "$RUN/input_files.txt"
```

Then run every step:

```bash
tbprism -p "$RUN" -i "$RUN/input_files.txt"           # without Docker
tbprism-docker -p "$RUN" -i "$RUN/input_files.txt"    # with Docker
```

The FASTQ file names must say which sample and which read (R1/R2) each file
is, e.g. `TB1234_S12_L001_R1_001.fastq.gz`; the
[manual](docs/MANUAL.md#3-preparing-a-sequencing-run) lists the accepted
forms. The per-sample reports end up in `$RUN/Reports/`. If the run stops,
run the same command again: finished steps are skipped.

### 2. Run only part of the pipeline

`--steps` takes step names and group names, separated by commas, and always
runs them in pipeline order. The groups are `qc` (`new_seqrun`, `fastqc`,
`quality_trim`, `read_taxonomy`), `mapping` (`map`, `mtbseq`), `analysis`
(`comparative_analysis`, `cluster_detection`, `resistance`) and `reporting`
(`write_reports`, `delete_temp_dirs`). `tbprism --list-steps` prints them.

```bash
# Only QC: import, FastQC, trimming and Kraken2
tbprism -p "$RUN" -i "$RUN/input_files.txt" --steps qc

# Transmission clusters, without resistance
tbprism -p "$RUN" -i "$RUN/input_files.txt" \
  --steps qc,mapping,comparative_analysis,cluster_detection,write_reports

# Resistance, without clusters (the samples are not added to the comparison pool)
tbprism -p "$RUN" -i "$RUN/input_files.txt" \
  --steps qc,mapping,resistance,write_reports

# Later: add the part you left out, then clean up
tbprism -p "$RUN" --steps resistance,write_reports,delete_temp_dirs

# Redo resistance and the reports, e.g. after updating the catalog
tbprism -p "$RUN" --steps resistance,write_reports
```

With Docker, use the same lines with `tbprism-docker` in place of `tbprism`.

- Steps need the output of the steps before them: both clusters and
  resistance need `qc` and `mapping` first, and clusters also need
  `comparative_analysis`. Once a step has run, later commands don't need to
  repeat it (`--input-files` is only needed with `new_seqrun`).
- Leave out `delete_temp_dirs` until you are done with the batch:
  resistance needs the mapped reads (`GATK_Bam/`) that it deletes.
- `write_reports` reports whatever has been done so far; running it again
  writes new, timestamped reports next to the old ones.

### 3. Delete a sample from the database

To remove a sample from all the shared data in `master_dir`, for example one
that turned out to be mislabelled or contaminated:

```bash
tbprism --steps remove_sample --sample-ids TB1234              # without Docker
tbprism-docker --steps remove_sample --sample-ids TB1234       # with Docker
tbprism --steps remove_sample --sample-ids TB1234,TB1235       # several samples
```

Nothing is removed until you confirm. TB-PRISM first lists every file it
would delete and how many rows each table would lose, then asks:

```
1 : Yes, remove
2 : No, cancel
Enter number:
```

It removes the sample from the comparison pool, the cluster tables, and the
resistance and taxonomy archives. It keeps the sample's batch directory in
`seqruns/` and the local mutation catalog, and marks the sample as
`removed` in `Sample_directory/sample_directory.tsv`, as a record that it
existed. With Docker, the `-i` in `tbprism-docker` is what lets you answer;
without a terminal to answer in, nothing is removed.

### 4. Build a minimum spanning tree

To see how closely a group of samples is related, for example a suspected
outbreak, list their IDs, one per line, and run `build_mst`:

```bash
printf "TB1234\nTB1240\nTB1302\nTB1377\n" > outbreak_ids.txt

tbprism --steps build_mst --sample-ids-file outbreak_ids.txt --output-dir outbreak_mst          # without Docker
tbprism-docker --steps build_mst --sample-ids-file outbreak_ids.txt --output-dir outbreak_mst   # with Docker
```

The samples can come from any batches, but each must already be in the
comparison pool (its batch went through `comparative_analysis`). The step
writes two files to `outbreak_mst/`:

- `mst_distance_matrix.tsv`: the SNP distance between every pair of samples.
- `mst.nwk`: the minimum spanning tree, in Newick format. Branch lengths
  are SNP distances.

For a large group the step first estimates how long the comparison will
take, and if that is more than 3 hours asks whether to use a faster
approximation (see the [manual](docs/MANUAL.md#build_mst-a-tree-for-chosen-samples)).

**Viewing the tree.**

- **[GrapeTree](https://achtman-lab.github.io/GrapeTree/MSTree_holder.html)**
  (recommended) draws minimum spanning trees as they are usually shown:
  samples as nodes, connected by lines whose lengths are the SNP
  distances. Open the page and drag `mst.nwk` into the browser window.
  GrapeTree can also colour the nodes by properties of the samples (batch,
  lineage, resistance, ...) from a table with an `ID` column of sample IDs;
  see the [GrapeTree documentation](https://enterobase.readthedocs.io/en/latest/grapetree/grapetree-about.html).
- **[iTOL](https://itol.embl.de/upload.cgi)** can open `mst.nwk`, but it
  has no minimum-spanning-tree layout: it draws the tree as a phylogenetic
  tree (rectangular, circular or unrooted), with every sample as a leaf. In
  an MST some samples sit between others; iTOL shows each such sample as a
  leaf on a branch of length 0 next to the point where its neighbours
  branch off. The unrooted layout is the closest to an MST picture. iTOL is
  useful for its annotation options, but use GrapeTree to see the MST
  itself.

## Quickstart: validating your resistance-calling toolchain

`demo_data/DEMO001_L1_R{1,2}.fq.gz` is a tiny (~1,100 read pairs, ~45KB
gzipped each), synthetic paired-end read set — simulated from an 8kb window
of the bundled H37Rv reference around *rpoB* (see
`scripts/generate_demo_data.py`), with one deliberately injected mutation:
*rpoB* p.Ser450Leu (`NC_000962.3:761154 TCG>CTT`), the WHO catalogue's
grade-1 rifampicin-resistance variant. No other mutations are introduced,
so the expected result is fully deterministic — exactly one variant, at
exactly that position, graded as conferring rifampicin resistance.

This doesn't require a Kraken2 database, MTBseq, or an already-configured
`master_dir` — it's fully self-contained, and exercises the
resistance-calling toolchain specifically (bwa, samtools, freebayes,
bcftools, snpeff, Snakemake, and the WHO-catalogue matching in R), which is
most of what a fresh install actually needs to get right:

```bash
# The bundled BED file (dependencies/resistance_catalog/) already covers
# every resistance-relevant region, including rpoB, so nothing needs
# creating for this demo - just a place to run bwa/samtools from.
mkdir -p quickstart/seqruns/run/GATK_Bam
cd quickstart/seqruns/run

# Align against the bundled reference (mirrors what the pipeline itself does
# for real samples - see io_run_bwa_dedup())
REF=$(Rscript -e 'cat(tbprism:::io_bundled_data_path("M._tuberculosis_H37Rv_2015-11-13.fasta"))')
bwa index "$REF"   # skip if you've already indexed it
bwa mem -R '@RG\tID:DEMO001_L1\tSM:DEMO001\tPL:Illumina\tLB:L1' "$REF" \
    /path/to/TB-PRISM/demo_data/DEMO001_L1_R1.fq.gz /path/to/TB-PRISM/demo_data/DEMO001_L1_R2.fq.gz \
  | samtools sort -o GATK_Bam/DEMO001_L1.sorted.bam -
samtools rmdup GATK_Bam/DEMO001_L1.sorted.bam GATK_Bam/DEMO001_L1.gatk.bam
# samtools index names its output <input>.bam.bai; MTBseq's own convention
# (and what the Snakefile's rules expect) is <sample>.gatk.bai - rename,
# don't skip this, or the next step fails with a MissingInputException.
samtools index GATK_Bam/DEMO001_L1.gatk.bam
mv GATK_Bam/DEMO001_L1.gatk.bam.bai GATK_Bam/DEMO001_L1.gatk.bai
rm GATK_Bam/DEMO001_L1.sorted.bam
```

```r
library(tbprism)
Sys.setenv(TB_PRISM_DIR = "/path/to/TB-PRISM")

ref_genome = tbprism:::io_bundled_data_path("M._tuberculosis_H37Rv_2015-11-13.fasta")
bedfile = file.path("/path/to/TB-PRISM/dependencies/resistance_catalog",
                    "resistance_mtbseqname_50upstream.bed")
tbprism:::io_run_snakemake(
  env = "snakemake",
  snakefile = "/path/to/TB-PRISM/snakefiles/Snakefile",
  nc = 2,
  ref_genome = normalizePath(ref_genome),
  bedfile = normalizePath(bedfile)
)
```

Run from the directory containing `GATK_Bam/`. Once it finishes,
`res_region_variants/DEMO001_L1.vcf` should have exactly one variant, at
position 761154, `TCG>CTT`, annotated `rpoB p.Ser450Leu` — and matching it
against the bundled WHO catalogue (`load_resistance_catalogs()` +
`find_sample_mutations()`, the same functions `step_resistance()` itself
uses) should resolve it to `WHO_16528`, graded "1) Assoc w R" for
rifampicin. If all of that lines up, your resistance-calling toolchain is
correctly installed.

## Known limitations

Worth checking here before filing an issue:

- **Linux only.** Relies on `/dev/shm`, `system()`/POSIX shell semantics,
  `file.symlink()`, and `parallel::mclapply()` (which forks — it silently
  drops to a single core rather than erroring on Windows). Won't run on
  Windows; hasn't been tested on macOS.
- **MTBseq version/parameter sensitivity.** MTBseq's own quality-filter
  parameters (`cf4_cr4_fr75_ph4` etc.) are baked into several
  filename-matching patterns this pipeline uses to find MTBseq's output
  (`dependencies/MTBseq_steps.tsv` / `filename_patterns.yml`). A different
  MTBseq version or filter configuration needs those patterns updated to
  match, or file-matching silently fails to find your output.
- **`ask_user`-type policies need a real human.** Any `update_policy`/
  `*_include_policy` set to an `ask_user*` value makes that step
  interactive — it will hang forever if the pipeline is invoked from an
  unattended batch job/scheduler. Set those to a non-interactive value
  (`skip`/`replace`/`quit`) for automated use.
- **Docker + resource limits**: Docker's default `/dev/shm` (64MB) is too
  small to usefully RAM-stage a real Kraken2 database — set `--shm-size`
  explicitly. `parallel::detectCores()`/`nproc` are not cgroup-aware inside
  a container, so `parameters.yml`'s `nc: "available"` silently ignores a
  `--cpus` limit — set `nc` to an explicit number instead. See
  [Docker](#option-1-docker-recommended) above.
- **Updating the bundled WHO catalogue** (a new edition, or a different
  reference genome build) means preparing the reformatted table/VCF files
  yourself and replacing `dependencies/resistance_catalog/`'s copies
  directly — this repository doesn't include a script to build them from
  the WHO's own publication format.
- **No CRAN release / no pre-built binaries.** Installing means building
  several packages with native code (`vcfR`, `Biostrings`, `data.table`,
  `fs`, ...) from source, which takes a few minutes and needs a working
  compiler toolchain (see the [Docker](#option-1-docker-recommended) image if you'd rather not
  deal with this directly).

## License

GPL-3. See [`LICENSE`](LICENSE).
