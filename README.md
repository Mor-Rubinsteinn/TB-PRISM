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

**Reference data**: the H37Rv reference genome FASTA ships inside the
package itself (`tbprism/inst/extdata/`, canonical copy at
`reference_data/` in the repo root, ~4.4MB) — nothing to source or place
yourself for it. `TB_PRISM_REFERENCE_DATA` overrides the directory it's
resolved from, if you need a different reference build without waiting
for a new package version.

The resistance catalog - the [WHO catalogue of mutations associated with
*M. tuberculosis* drug resistance](https://www.who.int/publications/i/item/9789240082410)
(reformatted into the table/VCF files named under `resmut_catalg` in
`dependencies/filenames.yml` as `whotable`/`whovcf`), the genomic regions
it applies to (`resmut_catalg$regions`), and the matching BED file
`snakefiles/Snakefile`'s `bed_intersection` rule filters against
(`resmut_catalg$bedfile`) - similarly ships under
`dependencies/resistance_catalog/` (~6.5MB), rather than needing separate
setup under every `master_dir`. The *local* mutation catalog files
alongside it under `master_dir` (`resmut_catalg$localtable`,
`resmut_catalg$localvcf`) don't need supplying either — the pipeline
creates them, empty, on first use, then grows them over time.

Comparative analysis's tiered draft-level screening (lineage-informative
positions, then increasingly large SNP subsets, then the full genome)
similarly ships its own reference data under `dependencies/draft_genomes/`
(~1.6MB): each draft level's `SNP_positions_<level>.tab` genomic-position
list, and a matching `<reference_name>.fasta`/`_genes.txt` reference
genome pair for MTBseq's own comparative-analysis steps — both named per
level in `dependencies/draft_table.tsv`. Each reference pair is copied
into MTBseq's own `var/ref/` directory the first time that draft level is
actually used (comparative analysis / cluster detection), so MTBseq's own
installation directory needs to be writable the first time — a real
constraint if MTBseq is installed system-wide under a different user.

The following, by contrast, is *not* included in this repository and must
be supplied under a `master_dir` you configure (see below):

- A [Kraken2 database](https://benlangmead.github.io/aws-indexes/k2) covering
  at least genus *Mycobacterium* (path configured as `kraken_db_path` in
  [`dependencies/parameters.yml`](dependencies/parameters.yml); also prompted
  for interactively on first use, or overridden via `TB_PRISM_KRAKEN_DB` —
  see Configuration below). This one isn't bundled: real Kraken2 databases
  run from several hundred MB to tens of GB, far past "not particularly
  heavy."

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
docker build -t tbprism:dev .
```

The H37Rv reference genome and WHO catalogue are already in the image
(bundled with the package, see Reference data above). `master_dir`, a
Kraken2 database, and the directory your raw FASTQ files actually live in
are real, potentially large, growing data that isn't — mount them at
`docker run` time.

**Mount every path at the same location inside the container as on the
host** (`-v /real/host/path:/real/host/path`, not an aliased container-side
path like `/data/master_dir`). This matters for two separate reasons:

- Anything the container needs to read that lives *outside* whatever you
  mount is invisible to it — including a raw-FASTQ source directory your
  `input_files_list` references, or the target of a symlink pointing
  outside a mounted directory. Mounting it at the same absolute path means
  paths already written down elsewhere (an existing `input_files_list`, a
  symlink) resolve correctly without editing anything.
- `project_dir` (and other paths) get recorded as-given into cumulative,
  cross-run files (`Sample_directory/sample_directory.tsv`,
  `Taxa_summary_all/Taxa_summary_all.tsv`'s `dir` column, ...) — process
  running inside a container has no way to know what a path "really" is on
  the host, only what it was told. Alias it to `/data/project` and that
  alias, not anything meaningful, is what ends up permanently recorded.

`project_dir` also isn't mounted separately at all: it must be a
subdirectory of `master_dir/seqruns/` (exactly two directories below
`master_dir`), matching every other project's layout — the resistance
step's Snakemake workflow locates `master_dir`'s resistance catalog via a
relative path assuming exactly that depth. Since `master_dir` is already
mounted, `project_dir` is visible for free as long as it's nested inside
it; mounting it separately (especially at a different alias) breaks that
assumption.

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
  --user "$(id -u):$(id -g)" \
  --shm-size=100g \
  -v "$MASTER_DIR":"$MASTER_DIR" \
  -v "$FASTQ_DIR":"$FASTQ_DIR":ro \
  -v "$KRAKEN_DB":"$KRAKEN_DB" \
  -e TB_PRISM_MASTER_DIR="$MASTER_DIR" \
  -e TB_PRISM_KRAKEN_DB="$KRAKEN_DB" \
  -e HOME=/tmp \
  tbprism:dev \
  Rscript -e "library(tbprism); run_pipeline(input_files_list = '$PROJECT_DIR/input_files.txt', project_dir = '$PROJECT_DIR')"
```

(All `-v`/`-e`/`--user` flags go *before* the image name (`tbprism`) —
anything after it is passed to the container's own command, not to
`docker run` itself. `:ro` mounts the FASTQ source read-only, since the
container never needs to modify your raw sequencing data.)

**`--user "$(id -u):$(id -g)"`**: without it, the container runs as root
(the Dockerfile never switches user), and since a bind mount is just the
same host files viewed from inside the container, every file the pipeline
creates under `master_dir`/`project_dir` ends up owned by root on the host
too — root in the container *is* UID 0 on the host, Docker doesn't remap
it. Passing your own UID/GID makes the container write those files as you
instead. The one side effect: that UID has no passwd entry inside the
container, so `$HOME` won't resolve on its own — `-e HOME=/tmp` covers the
one place that matters, `load_config()`'s interactive `master_dir`/Kraken
DB prompts, which persist their answer to `~/.Renviron` on first use. You
shouldn't actually hit that prompt here since `TB_PRISM_MASTER_DIR`/
`TB_PRISM_KRAKEN_DB` are already passed explicitly above, but it's a cheap
safeguard against a confusing failure if you ever do.

A bind-mounted directory isn't copied into the container — the container
reads and writes the same files on the host (or network share) directly, so
`master_dir` keeps growing at its real host path exactly as it would
without Docker; nothing about it is reset or duplicated between runs.

Two things to know if you run under resource limits:

- **`--shm-size`**: Docker's default `/dev/shm` is 64MB, far too small for
  staging a real Kraken2 database in RAM (`io_copy_path_to_ram()` degrades
  gracefully rather than crashing if it doesn't fit, but you lose the speed
  benefit) — size it well above your actual database's size (`du -sh` it
  first if unsure), not just comfortably above 0.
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

### From the command line

`bin/tbprism` runs the same pipeline from a shell (it is also installed
with the package, at `system.file("bin", "tbprism", package = "tbprism")`,
and is on `PATH` in the Docker image):

```bash
tbprism --project-dir /path/to/this/sequencing/run --input-files input_files.txt
```

`--steps` picks steps or step groups (`tbprism --list-steps` lists them),
and `tbprism --help` shows every option.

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
  [Docker](#docker) above.
- **Updating the bundled WHO catalogue** (a new edition, or a different
  reference genome build) means preparing the reformatted table/VCF files
  yourself and replacing `dependencies/resistance_catalog/`'s copies
  directly — this repository doesn't include a script to build them from
  the WHO's own publication format.
- **No CRAN release / no pre-built binaries.** Installing means building
  several packages with native code (`vcfR`, `Biostrings`, `data.table`,
  `fs`, ...) from source, which takes a few minutes and needs a working
  compiler toolchain (see the [Docker](#docker) image if you'd rather not
  deal with this directly).

## License

GPL-3. See [`LICENSE`](LICENSE).
