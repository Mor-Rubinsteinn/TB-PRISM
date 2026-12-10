# External tools used by TB-PRISM

The external programs the pipeline calls, the step each belongs to, and the
versions in the `tbprism:dev` Docker image (versions read from the image with `conda list`; pinned in
the `Dockerfile` since 2026-11-18).

| Tool | Version in image | Pipeline step | What it does | Pinned? |
|---|---|---|---|---|
| FastQC | 0.12.1 | `fastqc` | Per-file read QC | Yes (`Dockerfile`) |
| MultiQC | 1.18 | `fastqc` | Combines FastQC reports (the QC table that `map` reads) | Yes (`envs/multiqc.yml`, `envs/tbprism-tools.yml`) |
| Trimmomatic | 0.39 | `quality_trim` | Paired-end trimming (`TrimmomaticPE`) | Yes |
| Kraken2 | 2.17.1 | `read_taxonomy` | Read classification against the Kraken2 database | Yes (`Dockerfile`) |
| bwa | 0.7.17 (in the `bioconda` env, via MTBseq) | `map` | `bwa mem` alignment to H37Rv | Through MTBseq's environment |
| samtools | 1.6 (same env) | `map` | sort, index, `rmdup` | Pinned by MTBseq's environment |
| MTBseq | 1.0.4 (the binary prints "1.0.3") | `mtbseq` | `TBpile`, `TBlist`, `TBvariants`, `TBstats`, `TBstrains` | Yes (`envs/bioconda.yml`) |
| MTBseq | same | `cluster_detection` | `TBjoin`, `TBamend`, `TBgroups` (SNP-distance clustering) | Yes |
| Snakemake | 8.11.3 | `resistance` | Runs the variant-calling workflow | Yes (`envs/snakemake.yml`, `envs/tbprism-tools.yml`) |
| samtools | 1.24 (base env) | `resistance` (Snakefile) | Restricts the BAM to resistance regions, then indexes it | Yes (`Dockerfile`) |
| freebayes | 1.3.10 | `resistance` (Snakefile) | Variant calling | Yes (`Dockerfile`) |
| bcftools | 1.24 | `resistance` (Snakefile) | `filter` (QUAL, AO, strand bias) and `norm` | Yes (`Dockerfile`) |
| htslib (`bgzip`, `tabix`) | 1.24 | `resistance` (Snakefile) | Compresses and indexes the VCFs | Yes (`Dockerfile`) |
| SnpEff | 5.4.0c, database `Mycobacterium_tuberculosis_h37rv` | `resistance` (Snakefile) | Annotates variants | Yes (`Dockerfile`) |
| R | 4.4.3 | all steps | Runs tbprism 0.2.0 | Yes (`r-base=4.4.3`, `Dockerfile`) |
| Java | 27.0.1.1 (`trimmomatic` env, the `java` on `PATH`); 25.0.2 (base env); 1.8.0 (`bioconda` env) | `quality_trim`, `fastqc`, `mtbseq`, SnpEff | Runtime for those tools | No: follows the tools |

## Notes

- **Mapping is not done by MTBseq.** `step_map` runs bwa, `samtools sort` and
  `samtools rmdup` itself (`io_run_bwa_dedup()`) and writes `*.gatk.bam`
  directly. The GATK 3.8 and Picard 3.0.0 that sit in MTBseq's environment are
  not run, and neither are MTBseq's own `TBbwa` and `TBrefine`.
- **Two samtools and two bwa in the image.** `map` uses samtools 1.6 and bwa
  0.7.17 inside MTBseq's environment (MTBseq needs them); the resistance
  Snakefile uses samtools 1.24 from the base environment. The base
  environment also has bwa 0.7.19, which is only used to index the reference
  when the image is built. A bare `samtools --version` in the image shows 1.24.
- **Which Java runs what.** Three Javas are installed: 1.8.0 in the `bioconda`
  env (MTBseq, GATK, Picard), 25.0.2 in the base env, and 27.0.1.1 in the
  `trimmomatic` env. That env comes first on `PATH` in the image, so the
  `java` that FastQC and Trimmomatic find is 27.0.1.1. None of the Javas is
  pinned.
- **Versions the programs print differ from the package versions.** MTBseq
  1.0.4 prints "1.0.3", SnpEff 5.4.0c prints "5.4c", and bwa prints
  "0.7.17-r1188" and "0.7.19-r1273".
- **R packages of note:** vcfR 1.16.0, Biostrings 2.74.1, ShortRead 1.64.0,
  data.table 1.18.6.1, logger 0.4.3. The rest are listed in
  `tbprism/DESCRIPTION`.
- **Pinned means the exact version is fixed in the build files**, so a rebuild
  installs the same version. Every tool in the table is pinned (in the
  `Dockerfile` or `envs/*.yml`), except Java, which follows the tools that need
  it, and bwa/samtools in the `bioconda` env, which are fixed only through
  MTBseq 1.0.4. To change a version, edit the pin and update this file.
  For a methods section, also record the image digest
  (`docker image inspect tbprism:dev`).
- **Not wired in:** `snakefiles/Snakefile_mapping.smk` and
  `snakefiles/scripts/bam_to_position_table.py` (which needs `pysam`) are in
  the repo, but no R code calls them and `pysam` is not in the image.
- **Without Docker,** `envs/tbprism-tools.yml` installs the same versions
  of everything above except MTBseq and its bwa/samtools (in
  `envs/bioconda.yml`), in one environment. The only difference: Biostrings
  2.74.0 instead of 2.74.1, which bioconda doesn't have.
- **Basic Unix tools** are also called: `gzip`, `cp`, `df`, `nproc`, `head`,
  `tail`, `sed` and `bash`.
