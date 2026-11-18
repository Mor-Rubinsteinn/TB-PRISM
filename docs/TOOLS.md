# External tools used by TB-PRISM

The external programs the pipeline calls, the step each belongs to, and the
versions in the `tbprism:dev` Docker image (built 2026-11-09 from commit
`062041f`; versions read from the image with `conda list`).

| Tool | Version in image | Pipeline step | What it does | Pinned? |
|---|---|---|---|---|
| FastQC | 0.12.1 | `fastqc` | Per-file read QC | No |
| MultiQC | 1.18 | `fastqc` | Combines FastQC reports (the QC table that `map` reads) | Yes (`envs/multiqc.yml`) |
| Trimmomatic | 0.39 | `quality_trim` | Paired-end trimming (`TrimmomaticPE`) | Yes |
| Kraken2 | 2.17.1 | `read_taxonomy` | Read classification against the Kraken2 database | No |
| bwa | 0.7.17 (in the `bioconda` env, via MTBseq) | `map` | `bwa mem` alignment to H37Rv | Through MTBseq's environment |
| samtools | 1.6 (same env) | `map` | sort, index, `rmdup` | Pinned by MTBseq's environment |
| MTBseq | 1.0.4 (the binary prints "1.0.3") | `mtbseq` | `TBpile`, `TBlist`, `TBvariants`, `TBstats`, `TBstrains` | Yes (`envs/bioconda.yml`) |
| MTBseq | same | `cluster_detection` | `TBjoin`, `TBamend`, `TBgroups` (SNP-distance clustering) | Yes |
| Snakemake | 8.11.3 | `resistance` | Runs the variant-calling workflow | Yes (`envs/snakemake.yml`) |
| samtools | 1.24 (base env) | `resistance` (Snakefile) | Restricts the BAM to resistance regions, then indexes it | No |
| freebayes | 1.3.10 | `resistance` (Snakefile) | Variant calling | No |
| bcftools | 1.24 | `resistance` (Snakefile) | `filter` (QUAL, AO, strand bias) and `norm` | No |
| htslib (`bgzip`, `tabix`) | 1.24 | `resistance` (Snakefile) | Compresses and indexes the VCFs | No |
| SnpEff | 5.4.0c, database `Mycobacterium_tuberculosis_h37rv` | `resistance` (Snakefile) | Annotates variants | No |
| R | 4.4.3 | all steps | Runs tbprism 0.2.0 | Roughly (`r-base=4.4`) |
| Java | 25.0.2 (base and trimmomatic envs); 1.8.0 (`bioconda` env) | `quality_trim`, `fastqc`, `mtbseq`, SnpEff | Runtime for those tools | Follows the tools |

## Notes

- **Mapping is not done by MTBseq.** `step_map` runs bwa, `samtools sort` and
  `samtools rmdup` itself (`io_run_bwa_dedup()`) and writes `*.gatk.bam`
  directly. The GATK 3.8 and Picard 3.0.0 that sit in MTBseq's environment are
  not run, and neither are MTBseq's own `TBbwa` and `TBrefine`.
- **Two samtools in the image.** `map` uses 1.6 inside MTBseq's environment
  (MTBseq needs it); the resistance Snakefile uses 1.24 from the base
  environment.
- **R packages of note:** vcfR 1.16.0, Biostrings 2.74.1, ShortRead 1.64.0,
  data.table 1.18.6.1, logger 0.4.3. The rest are listed in
  `tbprism/DESCRIPTION`.
- **Unpinned tools can change on a rebuild.** Only MTBseq, MultiQC, Snakemake
  and Trimmomatic are pinned; the others take whatever conda resolves at build
  time. For a methods section, record `conda list` output from the image used
  together with the image digest (`docker image inspect tbprism:dev`).
- **Not wired in:** `snakefiles/Snakefile_mapping.smk` and
  `snakefiles/scripts/bam_to_position_table.py` (which needs `pysam`) are in
  the repo, but no R code calls them and `pysam` is not in the image.
- **Basic Unix tools** are also called: `gzip`, `cp`, `df`, `nproc`, `head`,
  `tail`, `sed` and `bash`.
