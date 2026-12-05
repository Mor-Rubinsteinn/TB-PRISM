# TB-PRISM user manual

This manual explains how to run TB-PRISM day to day, with examples. For
installation, see the [README](../README.md#installation). The examples use
the `tbprism` command; the same runs can be started from R with
`run_pipeline()` (see [From R](#from-r)).

Contents:

1. [How TB-PRISM organises data](#1-how-tb-prism-organises-data)
2. [Before the first run](#2-before-the-first-run)
3. [Preparing a sequencing run](#3-preparing-a-sequencing-run)
4. [Running the pipeline](#4-running-the-pipeline)
5. [Running with Docker](#5-running-with-docker)
6. [Unattended runs](#6-unattended-runs)
7. [Changing settings for one run](#7-changing-settings-for-one-run)
8. [Settings reference](#8-settings-reference)
9. [Stand-alone steps: trees and removing samples](#9-stand-alone-steps-trees-and-removing-samples)
10. [Outputs](#10-outputs)
11. [Troubleshooting](#11-troubleshooting)

---

## 1. How TB-PRISM organises data

TB-PRISM keeps two kinds of directories:

- **`master_dir`**: one directory for your whole lab, used by every run. It
  holds the cumulative data that later runs are compared against: the
  comparative-analysis sample pool, the taxonomy and resistance archives,
  the local mutation catalog, and the index of every sample ever analysed.
  It grows with every run and should be backed up.
- **A project directory** for each sequencing run, always at
  `master_dir/seqruns/<run name>`. It holds that run's FASTQ links, QC,
  trimmed reads, mapping, variant calls and reports.

```
master_dir/
├── seqruns/
│   ├── run_2026_11_01/        ← a project directory
│   └── run_2026_11_15/
├── Comparative_analysis/      ← shared sample pool, used for clustering
├── Resistance/                ← archive of resistance results
├── Taxa_summary_all/          ← archive of Kraken2 results
├── Sample_directory/          ← index of every sample ever analysed
└── resistance_catalog/        ← local mutation catalog
```

The project directory must be exactly two levels below `master_dir` (in
`seqruns/`): the resistance step finds the catalog by a relative path that
assumes this. The [README](../README.md#the-master-directory-master_dir)
shows the layout in more detail, including what is inside a project
directory.

## 2. Before the first run

TB-PRISM needs two paths: `master_dir`, and the Kraken2 database
(downloaded as described in the
[README](../README.md#download-a-kraken2-database-needed-for-both-options)).
Set them in R's own settings file, `~/.Renviron` (create it if it doesn't
exist), one per line:

```
TB_PRISM_MASTER_DIR=/data/tb/master_dir
TB_PRISM_KRAKEN_DB=/data/kraken2/k2_standard_08gb
```

If they aren't set and you run the pipeline in a terminal, it asks for each
path once and writes the answer to `~/.Renviron` for you.

**Use `~/.Renviron`, not `export` in `~/.bashrc`.** R reads `~/.Renviron`
every time it starts, and its values replace any set in the shell. So once
a path is in `~/.Renviron` (for example after the pipeline asked for it),
`export TB_PRISM_MASTER_DIR=...` or `TB_PRISM_MASTER_DIR=... tbprism ...`
has no effect. To change the path for good, edit `~/.Renviron`. To use a
different one for one run, for example a test `master_dir`, use `--set`,
which wins over both:

```bash
tbprism -p /data/test/master_dir/seqruns/test_run --set dirs.master_dir=/data/test/master_dir
```

(Inside Docker there is no `~/.Renviron`, so the `-e` options of
`docker run` work as expected.)

Check what the pipeline will use (this changes nothing):

```bash
tbprism --show-config dirs.master_dir
tbprism --show-config cutoffs
```

`--show-config` shows the values in the YAML files, plus any `--set`; the
`~/.Renviron` values are applied when a run starts.

## 3. Preparing a sequencing run

**Name the FASTQ files** so the pipeline can tell the sample ID, the
library and the read direction apart. The sample ID may contain only
letters and digits (no `_` or `-`). Accepted forms:

| Form | Example |
|---|---|
| `ID_Library_R1.fastq.gz` | `TB1234_L1_R1.fastq.gz` |
| `ID_Library_..._R1_....fastq.gz` (Illumina style) | `TB1234_S12_L001_R1_001.fastq.gz` |
| `ID_R1.fastq.gz` (no library) | `TB1234_R1.fastq.gz` |
| `ID_1.fastq.gz` (SRA style) | `SRR1234567_1.fastq.gz` |

`.fq` and uncompressed files are accepted too. Every sample needs both R1
and R2.

**List the files** in a text file, one path per line. Use absolute paths:

```bash
RUN=/data/tb/master_dir/seqruns/run_2026_11_15
mkdir -p "$RUN"
ls -1 /data/sequencer/2026_11_15/*.f*q* > "$RUN/input_files.txt"
```

The raw files are not moved. By default the run links to them
(`import_mode: symlink`), so they must stay where they are. To copy them
into the project instead, add `--set import_mode=copy`.

## 4. Running the pipeline

### A full run

```bash
tbprism --project-dir "$RUN" --input-files "$RUN/input_files.txt"
```

Short forms: `-p` for `--project-dir`, `-i` for `--input-files`, `-s` for
`--steps`, `-c` for `--config`.

The steps, in order:

| Step | What it does |
|---|---|
| `new_seqrun` | Checks and imports the FASTQ files, writes `sample_info.tsv` |
| `fastqc` | Read quality control (FastQC, MultiQC) |
| `quality_trim` | Trimming (Trimmomatic) |
| `read_taxonomy` | Kraken2 classification, to flag samples that aren't *M. tuberculosis* complex |
| `map` | Mapping to H37Rv; samples failing the QC cutoffs are handled by `mtb_include_policy` |
| `mtbseq` | Variant calling and lineage (MTBseq) |
| `comparative_analysis` | Adds the samples to the shared pool in `master_dir` |
| `cluster_detection` | Compares the samples with all earlier ones to find transmission clusters |
| `resistance` | Drug resistance prediction from the WHO catalogue |
| `write_reports` | One report per sample |
| `delete_temp_dirs` | Offers to delete large intermediate directories |

Each step checks what is already done and skips it, so **running the same
command again continues an interrupted run** without redoing finished work.

Two more steps are **stand-alone**: they are never part of a normal run,
work on the shared data in `master_dir` rather than on one sequencing run,
and run only when you ask for them with `--steps`. They don't need
`--project-dir`. See [section 9](#9-stand-alone-steps-trees-and-removing-samples).

| Stand-alone step | What it does | Needs |
|---|---|---|
| `build_mst` | Distance matrix and minimum spanning tree for samples you choose | `--sample-ids-file`, `--output-dir` |
| `remove_sample` | Removes samples from all the shared data in `master_dir` | `--sample-ids` |

### Running some of the steps

`--steps` takes step names and/or group names, separated by commas. Steps
always run in the order above, however you list them.

```bash
# Only QC: import, FastQC, trimming, Kraken2
tbprism -p "$RUN" -i "$RUN/input_files.txt" --steps qc

# Redo resistance and the reports, e.g. after updating the catalog
tbprism -p "$RUN" --steps resistance,write_reports

# Mapping and everything after it
tbprism -p "$RUN" --steps mapping,analysis,reporting
```

The groups: `qc`, `mapping`, `analysis`, `reporting`, and `full` (all
standard steps; the stand-alone steps are not in any group).
`tbprism --list-steps` prints the steps and the groups with their members.

### The log

Each run writes its progress to the screen and to
`TB-PRISM_<user>.log` in the project directory. Look there first if a run
stops. It also lists any settings changed for the run (see
[section 7](#7-changing-settings-for-one-run)).

### From R

Every command-line option has an argument in `run_pipeline()`:

```r
library(tbprism)
run_pipeline(
  project_dir      = "/data/tb/master_dir/seqruns/run_2026_11_15",
  input_files_list = "/data/tb/master_dir/seqruns/run_2026_11_15/input_files.txt",
  steps            = c("resistance", "write_reports"),
  config_overrides = c("cutoffs.min_cover=30", "mtb_include_policy=takeall")
)
```

In R, a relative `input_files_list` is looked up in the project directory.

## 5. Running with Docker

With Docker, the `tbprism` command runs inside the container, and the
directories it needs are mounted at the same paths as on the host (see the
[README](../README.md#option-1-docker-recommended) for why). A small shell
function saves typing the mounts every time; put it in `~/.bashrc`:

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

Change the three paths at the top to yours (`fastq` is wherever your raw
FASTQ files are). The function also mounts the directory you run it from
and starts there, so relative paths such as `--output-dir outbreak_mst`
mean the same as without Docker. Any other file you name (a `--config`
file, an ID list) must be in one of the mounted directories.

Then use it exactly like `tbprism`:

```bash
tbprism-docker -p "$RUN" -i "$RUN/input_files.txt"
tbprism-docker -p "$RUN" --steps resistance --set report_res_mutations.report_2line=no
```

`-i` keeps the terminal connected to the container so you can answer the
pipeline's questions; leave it out for unattended runs.

**Who owns the files.** The container never runs as `root`.
It runs the pipeline as the owner of `master_dir`, with `master_dir`'s group, and
makes everything it creates group-writable (directories `rwxrwxr-x`, files
`rw-rw-r--`). So the results belong to you and your group, as if you had run
the pipeline without Docker. `TB_PRISM_USER` only sets the name used for the
log file (`TB-PRISM_<you>.log`).

If the container can't tell who to run as, it stops before running
anything, with a message saying what to pass. That happens when no
`master_dir` is given (`TB_PRISM_MASTER_DIR` not set, or not mounted), or
when `master_dir` itself belongs to `root`. For a command that needs no
`master_dir`, give your user directly:

```bash
docker run --rm -i --user "$(id -u):$(id -g)" tbprism:dev tbprism --help
```

To share `master_dir` with colleagues, keep it in a directory shared
through a group (one with the setgid bit, such as `/data/sharedfolder`,
group `users`), or set up an existing one once:

```bash
sudo chgrp -R users /data/tb/master_dir        # "users": your group
sudo chmod -R g+rwX /data/tb/master_dir
sudo find /data/tb/master_dir -type d -exec chmod g+s {} +
```

Everything TB-PRISM then creates there belongs to that group, which can
read and write it, with or without Docker. See the
[README](../README.md#sharing-master_dir-with-a-group).

Other choices, as `-e` options to `docker run`:

| Option | Effect |
|---|---|
| `-e TB_PRISM_UID=<uid>` / `-e TB_PRISM_GID=<gid>` | Run as this user / group instead |
| `--user <uid>:<gid>` | The same, as a `docker run` option |
| `-e TB_PRISM_UMASK=0022` | No group write permission on new files |
| `-e TB_PRISM_UID=0` | Run as `root` (the only way to); new files belong to `root` |

Earlier versions of the image ran as `root` unless given `--user`, and
left `root`-owned directories in `master_dir` that later runs can't write
to. The image now also refuses to start with a `master_dir` that belongs to
`root`. Give them back to yourself (this needs administrator rights):

```bash
sudo chown -R "$(id -u):$(id -g)" /data/tb/master_dir
```

## 6. Unattended runs

Some settings make the pipeline **ask you** what to do, for example when a
sample fails QC. When nobody answers (at once if no terminal is connected,
as in a scheduled job or `docker run` without `-i`; otherwise after 5
minutes), the run goes on with the answer in the last column, and the log
says which answer it used:

| Question | Setting | If nobody answers |
|---|---|---|
| Samples that failed QC: map them anyway? | `mtb_include_policy` | Skips the failed samples |
| Samples with low coverage: add to the comparative analysis? | `comparative_analysis_include_policy` | Skips them |
| Sample already in the comparative analysis from another run | `already_in_ca` | Replaces the earlier results |
| Resistance results differ from an earlier run | `update_policy.resistance` | Keeps the earlier results in `master_dir` (as `skip`); this run's own report still has the new ones |
| Kraken2 results differ from an earlier run | `update_policy.kraken` | Keeps the earlier results (default setting doesn't ask) |
| Delete intermediate directories? | `delete_temp_dirs_policy` | Leaves them in place |
| Keep the trimmed reads of non-tuberculosis samples? | `keep_NTM_trimmed` | Keeps them (default setting doesn't ask) |
| Sequencing date / platform / run name | `seqdate`, `seqplatform`, `seqrun` | Leaves it blank (defaults don't ask) |
| `build_mst`: the full-genome comparison will take long; go ahead? | `mst_runtime_warning_minutes` | Runs the full-genome comparison |
| `remove_sample`: remove these samples? | (always asks) | Cancels; nothing is removed |

The answers used when nobody answers never delete anything or replace
results already in `master_dir`. Only two questions still stop the run when
nobody answers, because there is no safe guess: where `master_dir` is and
where the Kraken2 database is, on the very first run. Set
`TB_PRISM_MASTER_DIR` and `TB_PRISM_KRAKEN_DB` (the Docker setup in
section 5 does) and they are never asked.

For unattended runs, decide each of these in advance. Keep the choices in a
YAML file and pass it to every scheduled run:

```yaml
# /data/tb/unattended.yml
mtb_include_policy: skip
comparative_analysis_include_policy: skip
update_policy:
  kraken: replace
  resistance: replace
delete_temp_dirs_policy: auto_confirm
```

```bash
tbprism -p "$RUN" -i "$RUN/input_files.txt" --config /data/tb/unattended.yml
```

To keep a long run going after you log out, start it in the background:

```bash
nohup tbprism -p "$RUN" -i "$RUN/input_files.txt" --config /data/tb/unattended.yml \
  > "$RUN/nohup.out" 2>&1 &
```

## 7. Changing settings for one run

All settings live in the YAML files in `dependencies/` (mostly
`parameters.yml`). You can change any of them **for one run only**,
without editing those files.

### On the command line: `--set`

```bash
tbprism -p "$RUN" -i "$RUN/input_files.txt" --set cutoffs.min_cover=30
```

The name is the setting's path in the YAML files, with dots between the
levels. For `parameters.yml` the `parameters.` part can be left out, so
`cutoffs.min_cover` and `parameters.cutoffs.min_cover` are the same. For the
other files, start with the file name: `resistance.res_catalog`,
`dirs.master_dir`. Repeat `--set` for several settings.

Examples:

```bash
# Stricter QC: at least 200 million bases and 95% Mycobacterium reads
tbprism -p "$RUN" -i "$RUN/input_files.txt" \
  --set cutoffs.mtbseq.fastqc.nbase=2e8 \
  --set cutoffs.mtbseq.kraken.genus.Mycobacterium=95

# A setting whose name contains spaces: quote the whole argument
tbprism -p "$RUN" -i "$RUN/input_files.txt" \
  --set "cutoffs.mtbseq.kraken.species-complex.Mycobacterium tuberculosis complex=85"

# Gentler trimming for short reads
tbprism -p "$RUN" -i "$RUN/input_files.txt" \
  --set trim_param.HEADCROP=10 --set trim_param.MINLEN=36

# Use 16 cores
tbprism -p "$RUN" -i "$RUN/input_files.txt" --set nc=16

# Report every mutation, including synonymous ones, for first-line drugs
tbprism -p "$RUN" --steps write_reports \
  --set report_res_mutations.first_line_mutations=all

# Leave out second-line drugs from the reports
tbprism -p "$RUN" --steps write_reports --set report_res_mutations.report_2line=no

# Show the top 3 taxa per level in the taxonomy summary, instead of 2
tbprism -p "$RUN" --steps read_taxonomy --set top_taxa.ntop=3

# Clear a value: null (here, never ask before a long tree computation)
tbprism --steps build_mst --sample-ids-file ids.txt --output-dir mst \
  --set mst_runtime_warning_minutes=null
```

Values are read the way they would be in the YAML files: `30`, `2e8`,
`TRUE` and `null` mean a number, a number, true and empty. Settings that
take words stay words, so `report_2line=no` is the word "no". A setting
that holds a list takes the values separated by commas
(`--set top_taxa.taxonnames=genus,species`).

### In a file: `--config`

For several settings, or the same settings for many runs, write a small
YAML file with only what you want to change, laid out like `parameters.yml`:

```yaml
# strict_qc.yml
cutoffs:
  min_cover: 40
  mtbseq:
    fastqc:
      nbase: 2.0e+08
mtb_include_policy: skip
```

```bash
tbprism -p "$RUN" -i "$RUN/input_files.txt" --config strict_qc.yml
```

To change settings in other files, use the file names as the top level:

```yaml
parameters:
  nc: 16
resistance:
  res_catalog: WHO-UCN-TB-2023.5
```

`--config` and `--set` can be combined and repeated. They apply in the
order given, so a later one wins:

```bash
# strict_qc.yml sets min_cover to 40; this run uses 35
tbprism -p "$RUN" --config strict_qc.yml --set cutoffs.min_cover=35
```

### With Docker

`--set` and `--config` go after `tbprism`, exactly as without Docker. With
the `tbprism-docker` function from [section 5](#5-running-with-docker):

```bash
# Without Docker
tbprism -p "$RUN" -i "$RUN/input_files.txt" --set nc=16 --set mtb_include_policy=skip

# With Docker, through the tbprism-docker function
tbprism-docker -p "$RUN" -i "$RUN/input_files.txt" --set nc=16 --set mtb_include_policy=skip
```

The same run with a plain `docker run`, spelling out the mounts the
function adds:

```bash
docker run --rm -i --shm-size=100g \
  -v /data/tb/master_dir:/data/tb/master_dir \
  -v /data/kraken2/k2_standard_08gb:/data/kraken2/k2_standard_08gb \
  -v /data/sequencer:/data/sequencer:ro \
  -e TB_PRISM_MASTER_DIR=/data/tb/master_dir \
  -e TB_PRISM_KRAKEN_DB=/data/kraken2/k2_standard_08gb \
  tbprism:dev tbprism -p "$RUN" -i "$RUN/input_files.txt" \
    --set nc=16 --set mtb_include_policy=skip
```

Here `$RUN` must be inside one of the mounted directories (normally
`master_dir/seqruns/...`). A `--config` file must be too: the container only
sees mounted directories, so keep such files in `master_dir` or in the
directory you run `tbprism-docker` from, which the function mounts:

```bash
# Without Docker
tbprism -p "$RUN" -i "$RUN/input_files.txt" --config ~/tb/strict_qc.yml

# With Docker: the file is in the current directory, which tbprism-docker mounts
cd ~/tb
tbprism-docker -p "$RUN" -i "$RUN/input_files.txt" --config strict_qc.yml
```

Quote a `--set` whose name or value has spaces, as without Docker:
`--set "cutoffs.mtbseq.kraken.species-complex.Mycobacterium tuberculosis complex=85"`.

### Checking a change before running

`--show-config` prints the settings with your changes applied, and exits
without running anything:

```bash
tbprism --show-config cutoffs --config strict_qc.yml --set cutoffs.min_cover=35
tbprism --show-config        # everything
```

Use it to find a setting's exact name, too.

### Mistakes are caught before the run starts

```
$ tbprism -p "$RUN" --set cutoffs.mincover=30
tbprism: Unknown config key 'parameters.cutoffs.mincover': 'parameters.cutoffs' has no key 'mincover'. Available keys there: kraken_compare, mtbseq, min_cover

$ tbprism -p "$RUN" --set mtb_include_policy=always
tbprism: Invalid value 'always' for config key 'parameters.mtb_include_policy'. Allowed values: skip, takeall, quit, ask_user

$ tbprism -p "$RUN" --set cutoffs.min_cover=high
tbprism: Config key 'parameters.cutoffs.min_cover' expects a number, got 'high'.
```

Only settings that already exist can be changed.

### What is recorded

- Every changed setting is written to the run's log.
- The complete set of settings the run used is saved in the project
  directory as `TB-PRISM_config_<date>_<time>.yml`, so you can always see
  later which settings produced a run's results. To repeat a run with
  exactly those settings, pass that file with `--config`.

### A warning about shared data

Some settings decide what goes into `master_dir`, which all runs share:
the QC and coverage cutoffs, trimming, the inclusion and update policies,
and the resistance catalog settings. If one run uses different values, the
shared pool will hold samples judged by different rules, which can affect
clustering and comparisons later. The log marks these changes as warnings.
Prefer changing them in `parameters.yml` for everyone, and use per-run
changes for re-analyses and tests.

## 8. Settings reference

Every setting you can change with `--set` or `--config`, with its default.
Names are given as used with `--set`; settings in `parameters.yml` need no
prefix, the others start with their file name (`resistance.`, `dirs.`, ...).
`tbprism --show-config` prints the current values.

### Resources and input

| Setting | Default | What it does |
|---|---|---|
| `nc` | `available` | Number of cores to use: a number, or `available` for all of them |
| `import_mode` | `symlink` | How the raw FASTQ files are brought into the run: `symlink` (a link to the original file; saves space) or `copy` (a copy; use when the originals may move or be deleted) |
| `kraken_db_path` | (placeholder) | The Kraken2 database. Usually set with `TB_PRISM_KRAKEN_DB` instead |
| `kraken_db_load` | `memory_map` | How Kraken2 reads the database: `memory_map` (copy it into memory once and use it for every sample; faster, needs RAM as large as the database) or `disk` (read it from disk for every sample) |

### Turning steps off

| Setting | Default | Options |
|---|---|---|
| `quality_trim_policy` | `run` | `run`: trim the reads with Trimmomatic. `skip`: don't trim; the later steps use the raw reads as they are |
| `read_taxonomy_policy` | `run` | `run`: classify the reads with Kraken2 and flag samples that are not mostly *M. tuberculosis* complex. `skip`: don't run Kraken2 and don't need a Kraken2 database; every sample is treated as *M. tuberculosis* complex, and the report says the species was "Not checked (Kraken2 skipped)" |

Skipping a step this way is not the same as leaving it out of `--steps`: the
later steps know it was skipped and use the raw reads or skip the species
check, instead of looking for files that were never made. Both settings
change what goes into `master_dir` (untrimmed reads, samples whose species
was not checked), so the log marks them as warnings (see
[A warning about shared data](#a-warning-about-shared-data)).

```bash
# No trimming and no Kraken2
tbprism -p "$RUN" -i "$RUN/input_files.txt" \
  --set quality_trim_policy=skip --set read_taxonomy_policy=skip
tbprism-docker -p "$RUN" -i "$RUN/input_files.txt" \
  --set quality_trim_policy=skip --set read_taxonomy_policy=skip
```

### Quality control and taxonomy cutoffs

| Setting | Default | What it does |
|---|---|---|
| `cutoffs.mtbseq.fastqc.nbase` | `1.5e+08` | Minimum total number of bases a sample needs |
| `cutoffs.mtbseq.fastqc.mingc` / `maxgc` | `63` / `67` | Accepted range of GC content, in percent |
| `cutoffs.mtbseq.kraken.genus.Mycobacterium` | `90` | Minimum % of reads Kraken2 classifies as *Mycobacterium* |
| `cutoffs.mtbseq.kraken.species-complex.Mycobacterium tuberculosis complex` | `90` | Minimum % of reads classified as *M. tuberculosis* complex |
| `cutoffs.min_cover` | `25` | Minimum coverage depth for a sample to join the comparative analysis |
| `cutoffs.kraken_compare.percentage_diff` | `2` | How many percentage points a sample's Kraken2 result may differ from an earlier run's before it counts as changed |
| `cutoffs.kraken_compare.max_percentge` | `1` | Taxa below this percentage in both runs are ignored in that comparison |
| `top_taxa.taxonnames` | `genus, species-complex, species, sub-species` | The taxonomic levels in the taxonomy summary |
| `top_taxa.taxonsymbols` | `G, G1, S, S1` | Kraken2's codes for those levels, in the same order |
| `top_taxa.ntop` | `2` | How many top taxa per level the summary lists |

A sample that fails a QC cutoff is handled by `mtb_include_policy`, and one
below `min_cover` by `comparative_analysis_include_policy` (see Decisions,
below).

### Trimming (Trimmomatic)

| Setting | Default | What it does |
|---|---|---|
| `trim_param.HEADCROP` | `17` | Number of bases removed from the start of each read |
| `trim_param.SLIDINGWINDOW_Window_length` | `4` | Size of the sliding window, in bases |
| `trim_param.SLIDINGWINDOW_quality_cutoff` | `15` | A read is cut where the window's average quality falls below this |
| `trim_param.MINLEN` | `50` | Reads shorter than this after trimming are dropped |

### Decisions

These settings say what to do when the pipeline meets a choice. Each
option is listed below. `ask_user` asks you during the run; when nobody
answers, the run goes on as described in
[Unattended runs](#6-unattended-runs).

**`mtb_include_policy`** (default `ask_user`): samples that fail the QC or
species cutoffs above.
- `skip`: leave them out of mapping and everything after it
- `takeall`: analyse them anyway
- `quit`: stop the run
- `ask_user`: ask which to include

**`comparative_analysis_include_policy`** (default `ask_user`): samples
below `cutoffs.min_cover`.
- `skip`: leave them out of the comparative analysis (clusters and trees)
- `takeall`: add them anyway
- `quit`: stop the run
- `ask_user`: ask

**`already_in_ca`** (default `ask_user`): a sample that is already in the
comparative analysis from an earlier run.
- `skip`: keep the earlier data
- `replace`: use this run's data
- `ask_user`: list the samples and the run each was added from, and ask
  whether to replace them (all, none, or each separately). If nobody
  answers within 5 minutes, or no terminal is attached, this run's data
  replaces the earlier data and the log says so.

**`update_policy.resistance`** (default `ask_user`): a sample's resistance
result differs from the one already stored in `master_dir`.
- `skip`: keep the stored result
- `replace`: store this run's result
- `quit`: stop the run
- `ask_user`: show the differences and ask

The run's own report always has this run's result; the policy only decides
what is stored in `master_dir`.

**`update_policy.kraken`** (default `skip`): the same, for Kraken2 results.
Same options.

**`delete_temp_dirs_policy`** (default `ask_user`): at the end of the run,
the large intermediate directories (`Bam`, `GATK_Bam`, `Mpileup`, `Trimmed`,
`snakemake_logs`, ...).
- `ask_user`: list them and ask before deleting
- `auto_confirm`: delete them without asking
- `skip`: never delete them

**`keep_NTM_trimmed`** (default `TRUE`): when the intermediate directories
are deleted, whether to keep the trimmed reads of samples that are not
*M. tuberculosis* complex, for analysing them later with other tools.
- `TRUE`: keep them
- `FALSE`: delete them with the rest
- `ask_user`: ask

**`mst_runtime_warning_minutes`** (default `180`): for `build_mst`, the
estimated runtime, in minutes, above which it asks before a full-genome
comparison (and offers the faster draft-level one). `null`: never ask.

### Reports

**`report_res_mutations.first_line_mutations`** (default `no_synonymous`):
which mutations the sample report lists for first-line drugs.
- `status`: the resistance prediction only, no mutations
- `high`: plus mutations with a high probability of resistance (WHO grades 1 and 2)
- `high_unknown`: plus mutations of unknown effect (grade 3)
- `no_synonymous`: every mutation except synonymous ones
- `all`: every mutation

**`report_res_mutations.report_2line`** (default `yes`): whether the report
includes second-line drugs.
- `yes`: always
- `no`: never
- `high_1line`: only when resistance to a first-line drug is likely

**`report_res_mutations.second_line_mutations`** (default `no_synonymous`):
as `first_line_mutations`, for second-line drugs.

These change only the sample report (`write_reports`). The resistance
report and table in `Resistance/` always list every mutation.

**`seqdate`** (default `seqfile_date`): the sequencing date in the report.
- `seqfile_date`: the date of the raw FASTQ file
- `skip`: leave it blank
- `ask_user`: ask

**`seqplatform`** (default `skip`): the sequencing platform.
- `skip`: leave it blank
- `ask_user`: ask

**`seqrun`** (default `origdirname`): the sequencing run's name.
- `origdirname`: the name of the directory the raw FASTQ files are in
- `skip`: leave it blank
- `ask_user`: ask

### Other settings in `parameters.yml`

| Setting | Default | What it does |
|---|---|---|
| `max_backups.dir_size` | `3000000` | Old versions of the shared tables in `master_dir` are kept as dated backups; the oldest are deleted once a table's backups pass this many bytes |
| `is_BCG.*` | | Primer positions and thresholds for recognising BCG strains. Change them only if you know the method |

### Other files

| Setting | Default | What it does |
|---|---|---|
| `resistance.res_catalog` | `WHO-UCN-TB-2023.5` | The catalog name written in the reports. It doesn't select the catalog: the catalog files are in `dependencies/resistance_catalog/` |
| `resistance.LoF_grade2.effect` | | Variant effects that count as loss of function |
| `resistance.LoF_grade2.gene` | | Genes in which a loss-of-function variant is graded "2) Assoc w R - Interim", and for which drugs (WHO catalogue, table 1) |
| `resistance.highlevel_res` | | Mutations reported as conferring high-level resistance |
| `drugs.first_line`, `drugs.second_line` | | The drugs reported, by code and name |
| `dirs.master_dir` | (placeholder) | The master directory. Usually set with `TB_PRISM_MASTER_DIR` instead |
| `conda_env.mtbseq`, `conda_env.multiqc`, `conda_env.snakemake` | `bioconda`, `multiqc`, `snakemake` | The conda environments these tools are run in. When no environment of that name exists, the tool is run from `PATH` |

The rest of `dirs.yml`, `filenames.yml` and `filename_patterns.yml` holds
directory and file names. Changing them for one run would leave the results
where later runs don't look for them, so leave them alone.

## 9. Stand-alone steps: trees and removing samples

`build_mst` and `remove_sample` are not part of a normal run. They work on
the samples already in `master_dir`, from any number of earlier runs, so
they don't need `--project-dir` or `--input-files`. Run each on its own
with `--steps`.

### `build_mst`: a tree for chosen samples

Builds a pairwise SNP-distance matrix and a minimum spanning tree for a
group of samples you choose, for example a suspected outbreak.

**1. List the samples**, one ID per line. A table works too: only the first
column (tab-separated) is read.

```bash
printf "TB1234\nTB1240\nTB1302\nTB1377\n" > outbreak_ids.txt
```

Every sample must already be in the comparative analysis (that is, its run
went through the `comparative_analysis` step). If any is missing, the step
stops and lists the missing IDs, before comparing anything.

**2. Run it:**

```bash
tbprism --steps build_mst --sample-ids-file outbreak_ids.txt --output-dir outbreak_mst
```

**3. The results**, in `outbreak_mst/` (created if needed):

| File | Contents |
|---|---|
| `mst_distance_matrix.tsv` | SNP distance between every pair of samples |
| `mst.nwk` | The minimum spanning tree, in Newick format; branch lengths are SNP distances |

**Viewing the tree.** Open
[GrapeTree](https://achtman-lab.github.io/GrapeTree/MSTree_holder.html) and
drag `mst.nwk` into the browser window. GrapeTree draws it as a minimum
spanning tree: samples as nodes, connected by lines whose lengths are the
SNP distances. [iTOL](https://itol.embl.de/upload.cgi) and other tree
viewers (FigTree, ...) open the file too, but they have no
minimum-spanning-tree layout and draw it as a phylogenetic tree, with every
sample as a leaf. A sample that sits between others in the MST appears as a
leaf on a branch of length 0.

**Large groups.** By default the samples are compared over the whole
genome, which gets slow as the group grows. TB-PRISM estimates the time
first; when it's above `mst_runtime_warning_minutes` (180 by default) it
asks you to choose:

- **Full genome** (slower, exact): one matrix and one tree, as above.
- **Draft-level clustering** (faster): the tiered screening used by
  `cluster_detection`, within your group. Samples that end up far apart are
  only known to be far apart, without an exact distance, so you get one
  matrix and one tree for each cluster of two or more samples:
  `mst_distance_matrix_<cluster>.tsv` and `mst_<cluster>.nwk`. If no
  cluster has more than one sample, nothing is written, and the log says so.

To skip the question (for example in a script, where nobody can answer and
the step would stop), always use the full genome:

```bash
tbprism --steps build_mst --sample-ids-file outbreak_ids.txt --output-dir outbreak_mst \
  --set mst_runtime_warning_minutes=null
```

or raise the limit, e.g. `--set mst_runtime_warning_minutes=600`.
`--set nc=<cores>` makes it faster.

### `remove_sample`: removing samples from the shared data

Removes samples from everything in `master_dir` that combines several runs,
for example a sample that turned out to be mislabelled or contaminated, so
that it no longer appears in clustering or comparisons:

```bash
tbprism --steps remove_sample --sample-ids TB1234
tbprism --steps remove_sample --sample-ids TB1234,TB1235   # several samples
```

**What it removes:** the samples' rows in the resistance archive, the
comparative-analysis sample lists and files, the cluster tables, the
taxonomy summary and the sample-mutation table.

**What it keeps:**

- The samples' own project directories: nothing in `seqruns/` is touched.
- The local mutation catalog, since a mutation a sample contributed may
  matter for other samples.
- The sample index (`Sample_directory/sample_directory.tsv`): each sample
  keeps its row, with its `removed` column set to `removed`, so there is a
  record that it once existed.

**It always asks first.** Before changing anything it lists every file
that would be deleted and how many rows each table would lose, and waits
for you to answer "Yes, remove". If no one can answer (a script, or Docker
without `-i`), nothing is removed and the step stops. With Docker, use the
`tbprism-docker` function from [section 5](#5-running-with-docker), which
passes `-i`.

If no record of the IDs is found, the step says so and changes nothing.

### From R

```r
library(tbprism)
run_pipeline(steps = "build_mst",
             sample_ids_file = "outbreak_ids.txt", output_dir = "outbreak_mst")
run_pipeline(steps = "remove_sample", sample_ids = c("TB1234", "TB1235"))
```

## 10. Outputs

In the **project directory** (`master_dir/seqruns/<run>`):

| Directory or file | Contents |
|---|---|
| `sample_info.tsv` | The samples in the run, with their metadata |
| `Fastqfiles/` | Links to (or copies of) the raw FASTQ files, renamed uniformly |
| `FastQC/` | FastQC and MultiQC reports |
| `Trimmed/` | Trimmed reads (deleted at the end if you agree) |
| `Read_taxonomy/` | Kraken2 reports and the top-taxa summary |
| `Called/`, `Position_Tables/`, `Statistics/`, ... | MTBseq output: variants, coverage, mapping statistics, lineage |
| `res_region_variants/` | Variants in resistance-related genes |
| `Resistance/` | Resistance predictions per sample, in two forms (below) |
| `Clusters/` | The run's samples' transmission clusters |
| `Reports/` | **The final report for each sample** |
| `TB-PRISM_<user>.log` | The log |
| `TB-PRISM_config_<date>_<time>.yml` | The settings used by each run |

In **`master_dir`**: the cumulative archives and the comparative-analysis
pool described in [section 1](#1-how-tb-prism-organises-data).

**Resistance results.** Each sample's resistance prediction is written in
two forms, in the run's `Resistance/` and in `master_dir/Resistance/`:

- `<ID>_resistance_report.tsv`, for reading: a block per drug, with the
  drug's prediction and a table of its mutations.
- `<ID>_resistance_table.tsv`, for programs and spreadsheets: one table,
  one row per mutation, with the columns `Sample`, `Drug` and `Prediction`
  followed by the mutation's columns (position, ref, alt, gene,
  substitution, effect, frequency, coverage, WHO grade, ...). A drug with no
  mutations has one row with the mutation columns empty. Lines at the top
  starting with `#` give the sample, the catalog and the pipeline version:

  ```
  # Resistance table for 24TBS0001
  # Mutation catalog: WHO-UCN-TB-2023.5
  # tbprism v0.2.0
  Sample     Drug        Prediction                                Genomic Position  Ref  ...
  24TBS0001  Isoniazid   Mutation conferring high level resistance  2155168           C    ...
  24TBS0001  Isoniazid   Mutation conferring high level resistance  1673425           C    ...
  24TBS0001  Rifampicin  Mutation conferring resistance             761155            C    ...
  ```

  Read it with the `#` lines as comments, e.g. in R
  `read.delim(f, comment.char = "#", check.names = FALSE)`, in Python
  `pandas.read_csv(f, sep="\t", comment="#")`. Every table has the same
  columns, so all samples' tables stack into one; for example, in
  `master_dir/Resistance/`:

  ```bash
  grep -hv '^#' *_resistance_table.tsv | awk 'NR == 1 || $1 != "Sample"' > all_samples.tsv
  ```

## 11. Troubleshooting

**The run stops right away saying `master_dir` or the Kraken2 database isn't
configured.** Set `TB_PRISM_MASTER_DIR` and `TB_PRISM_KRAKEN_DB` (see
[section 2](#2-before-the-first-run)). The Kraken2 directory must contain
`hash.k2d`.

**A scheduled run hangs or stops at a question.** Set the decision settings
in advance (see [Unattended runs](#6-unattended-runs)).

**No samples are found.** Check the file names against the forms in
[section 3](#3-preparing-a-sequencing-run): the sample ID must be letters and
digits only, and each sample needs R1 and R2.

**`conda` is not found** (common under RStudio Server). Set
`TB_PRISM_CONDA_BIN` to the full path of the `conda` program, e.g.
`~/miniconda3/bin/conda`.

**In Docker, the run uses far more threads than the container has.** Pass
`--set nc=<number of CPUs>` (see the
[README](../README.md#option-1-docker-recommended)).

**A run was interrupted.** Run the same command again; finished steps are
skipped.

**A step waits about 5 minutes, then says it "could not acquire lock".**
TB-PRISM locks shared files in `master_dir` while it reads or changes them.
Check two things:

- That you can write to the directory named in the message
  (`ls -ld <directory>`). If it belongs to `root`, an older Docker image
  created it; see [section 5](#5-running-with-docker) for the `chown` fix. The message doesn't say this; it looks like a lock problem.
- That no other TB-PRISM run is active. If none is, the lock was left by a
  run that was killed; remove the `.lock` directory the message names.

**A changed `TB_PRISM_MASTER_DIR` or `TB_PRISM_KRAKEN_DB` is ignored.** The
value in `~/.Renviron` wins; see [section 2](#2-before-the-first-run).

**Checking the tools.** The
[Quickstart](../README.md#quickstart-validating-your-resistance-calling-toolchain)
in the README runs the resistance toolchain on a small demo sample with a
known result.
