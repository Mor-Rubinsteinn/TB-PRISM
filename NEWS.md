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
