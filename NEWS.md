# tbprism 0.2.0

* A `Dockerfile` bundles every external tool dependency (MTBseq, Kraken2,
  Trimmomatic, FastQC, MultiQC, Snakemake + bwa/samtools/bcftools/freebayes/
  snpeff, R itself, and the `tbprism` package) into one image, so nothing
  needs installing separately - only real, growing data (`master_dir`,
  `project_dir`, a Kraken2 database) is supplied at runtime via mounts.
  `envs/*.yml` has the same tool set as standalone conda environment specs,
  for anyone installing directly on a host instead.
* `master_dir` and `kraken_db_path` are now prompted for interactively the
  first time they're needed (if unconfigured), and the answer is saved to
  `~/.Renviron` so future sessions pick it up automatically - a fresh
  install no longer requires finding and editing tracked YAML files before
  anything works. A non-interactive session (Docker, CI, a batch job) fails
  immediately with a message naming the relevant environment variable,
  rather than surfacing a confusing error deep inside some later step.
* The H37Rv reference genome and the WHO catalogue of resistance mutations
  now ship with the package itself (`tbprism/inst/extdata/`, ~11MB) instead
  of being something every user has to separately source and place under
  `master_dir`. `TB_PRISM_REFERENCE_DATA` overrides this, for a newer WHO
  catalogue edition or a different reference build.

# tbprism 0.1.0

Initial public release.

* End-to-end pipeline (`run_pipeline()`) for one sequencing run at a time,
  with each step skipped automatically if its output already exists from a
  previous invocation:
  - Import and register a new sequencing run, with FASTQ validation and
    sample metadata extraction.
  - FastQC / MultiQC quality control.
  - Trimmomatic quality trimming.
  - Kraken2-based read taxonomy, to flag non-MTBC samples.
  - Reference mapping and variant calling via MTBseq.
  - Addition of samples to a shared, cross-run comparative-analysis pool.
  - Tiered SNP-distance transmission cluster detection (lineage / 300 SNPs /
    3,500 SNPs / 30k SNPs / full genome) against every previously sequenced
    sample, with minimum spanning tree construction.
  - Drug resistance prediction via a Snakemake variant-calling workflow
    (bwa/samtools/bcftools/freebayes/SnpEff) plus WHO-catalogue-based
    grading, including epistasis adjustments for BDQ/CFZ (Rv0678/mmpL5) and
    AMK/KAN (eis), against a local mutation catalog that grows over time.
  - Per-sample report generation and configurable cleanup of large
    intermediate directories.
* Individually callable step functions (`step_fastqc()`, `step_resistance()`,
  etc.) for running part of the pipeline, plus `step_remove_sample()` for
  retracting a previously added sample.
* Configuration via a single set of tracked YAML files
  (`dependencies/*.yml`), with environment-variable overrides
  (`TB_PRISM_DIR`, `TB_PRISM_MASTER_DIR`, `TB_PRISM_KRAKEN_DB`,
  `TB_PRISM_CONDA_BIN`) so a fresh clone can be pointed at machine-specific
  paths without editing tracked files.
* `testthat` test suite (138 tests) and a GitHub Actions CI workflow running
  `R CMD check` on every push/PR.
