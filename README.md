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

## Installation

There are two ways to install TB-PRISM. **Docker is the easier way and the
one we recommend.** The image contains R, the `tbprism` package and every
external tool (MTBseq, Kraken2, Trimmomatic, FastQC, MultiQC, Snakemake,
bwa, samtools, bcftools, freebayes, SnpEff), at versions that are pinned and
tested together (see [`docs/TOOLS.md`](docs/TOOLS.md)). You only need Docker
itself. Installing without Docker means building several R packages from
source and setting up five conda environments yourself; use it only if you
can't run Docker.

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

**1. Build the image** (once, and again after updating the repository):

```bash
git clone https://github.com/Mor-Rubinsteinn/TB-PRISM.git
cd TB-PRISM
docker build -t tbprism:dev .
```

**2. Check it works:**

```bash
docker run --rm tbprism:dev tbprism --help
docker run --rm tbprism:dev bash -c '$TB_PRISM_DIR/scripts/docker_smoke_test.sh'
```

The smoke test runs the resistance-calling toolchain on the bundled demo
data (see [Quickstart](#quickstart-validating-your-resistance-calling-toolchain)).

**3. Run the pipeline.** The H37Rv reference genome and the WHO catalogue
are already in the image. Three things are not, because they are your own,
large, growing data: `master_dir` (see [Configuration](#configuration)), the
Kraken2 database, and the directory your raw FASTQ files are in. Mount them
when you start the container:

```bash
MASTER_DIR=/path/to/master_dir       # real host path
RUN_NAME=my_sequencing_run           # becomes $MASTER_DIR/seqruns/$RUN_NAME
PROJECT_DIR="$MASTER_DIR/seqruns/$RUN_NAME"
FASTQ_DIR=/path/to/raw/fastq_files   # the directory your raw FASTQ files
                                      # actually live in - NOT input_files_list
                                      # itself, which already lives under
                                      # $PROJECT_DIR and needs no separate mount
KRAKEN_DB=/path/to/kraken2_db

docker run --rm \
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
- **Who owns the files.** The container runs the pipeline as the owner of
  `master_dir` (the directory given in `TB_PRISM_MASTER_DIR`), not as root,
  and gives new files `master_dir`'s group. New directories are
  `rwxrwxr-x` and new files `rw-rw-r--`, so other members of that group can
  write to them too. To share `master_dir` with a group, set it up once:

  ```bash
  sudo chgrp -R lab "$MASTER_DIR"           # "lab": your group
  sudo chmod -R g+w "$MASTER_DIR"
  sudo find "$MASTER_DIR" -type d -exec chmod g+s {} +   # new files inherit the group
  ```

  To run as a different user or group, pass `-e TB_PRISM_UID=<uid>` and/or
  `-e TB_PRISM_GID=<gid>`. `docker run --user` also still works.
  `-e TB_PRISM_USER="$(whoami)"` names the user inside the container, so the
  run's log is `TB-PRISM_<you>.log`, as outside Docker. Set
  `-e TB_PRISM_UMASK=0022` if you don't want group write permission.

  Directories that older images created as root stay root's: give them back
  with `sudo chown -R "$(id -u):$(id -g)" "$MASTER_DIR"`.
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
- **R** (developed with R ≥ 4.x), the packages listed in
  [`tbprism/DESCRIPTION`](tbprism/DESCRIPTION), and a compiler toolchain:
  several of them (`vcfR`, `Biostrings`, `data.table`, `fs`, ...) are built
  from source.
- **External command-line tools**, reachable either directly on `PATH` or
  through `conda run -n <env>` (the environment names are set per tool in
  [`dependencies/conda_env.yaml`](dependencies/conda_env.yaml)):
  - [MTBseq](https://github.com/ngs-fzb/MTBseq_source): mapping and variant calling
  - [Kraken2](https://github.com/DerrickWood/kraken2): taxonomic classification
  - [Trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic): read trimming
  - [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) / [MultiQC](https://multiqc.info/): quality reporting
  - [Snakemake](https://snakemake.readthedocs.io/): runs the resistance-region
    variant-calling workflow in `snakefiles/`, which calls `bwa`, `samtools`,
    `bcftools`, `tabix`/`bgzip`, `freebayes` and `snpeff` (with the
    `Mycobacterium_tuberculosis_h37rv` SnpEff database installed)
- **A Kraken2 database**, downloaded as described
  [above](#download-a-kraken2-database-needed-for-both-options).

**Steps**

```bash
git clone https://github.com/Mor-Rubinsteinn/TB-PRISM.git
cd TB-PRISM
```

```r
install.packages("remotes")
remotes::install_local("tbprism", dependencies = TRUE)
```

Then set up the conda environments referenced in `dependencies/conda_env.yaml`
for the tools run through `conda run`: MTBseq, MultiQC and Snakemake. They are
sensitive to versions, so use the ready-made specs in `envs/`
(`conda env create -f envs/bioconda.yml`, etc.), which pin versions known to
work together. `envs/tbprism-tools.yml` and `envs/trimmomatic.yml` cover the
remaining tools (Kraken2, FastQC, bwa, samtools, bcftools, freebayes, snpeff,
Trimmomatic), which the pipeline expects directly on `PATH` rather than via
`conda run`, so activate those two environments before running the pipeline,
not just create them.

To use the `tbprism` command from a shell, put it on your `PATH`:

```bash
ln -s "$(Rscript -e 'cat(system.file("bin", "tbprism", package = "tbprism"))')" ~/bin/tbprism
```

Set `TB_PRISM_CONDA_BIN` if `conda` isn't found when the pipeline runs (see
[Configuration](#configuration)).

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
tbprism --project-dir /path/to/master_dir/seqruns/my_run --input-files input_files.txt
```

`input_files.txt` lists the raw FASTQ files, one path per line. `--steps`
picks steps or step groups (`tbprism --list-steps` lists them), and
`tbprism --help` shows every option. The command is on `PATH` in the Docker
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
