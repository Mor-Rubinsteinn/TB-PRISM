# Snakefile_mapping.smk
# Replaces MTBseq steps: TBbwa, TBrefine, TBpile, TBlist, TBvariants
#
# Input:  paired FASTQ files in fastq/{sample}_R1.fq.gz, fastq/{sample}_R2.fq.gz
# Output: GATK_Bam/{sample}.gatk.bam  (used by Snakefile_resistance.smk)
#         Position_Tables/{sample}.gatk_position_table.tab
#         Called/{sample}.gatk_position_variants_cf{cf}_cr{cr}_fr{fr}_ph{ph}_outmode000.tab
#         Uncovered/{sample}.gatk_position_uncovered_cf{cf}_cr{cr}_fr{fr}_ph{ph}_outmode000.tab
#
# Intermediate files (BAM before GATK, mpileup) are deleted automatically.

configfile: "mapping_config.yaml"

REF          = config["reference"]
KNOWN_SITES  = config["gatk_known_sites"]
THREADS      = config.get("threads", 1)
MINCOVF      = config.get("mincovf", 4)
MINCOVR      = config.get("mincovr", 4)
MINFREQ      = config.get("minfreq", 75)
MINPHRED     = config.get("minphred", 4)

CALLED_SUFFIX = f"cf{MINCOVF}_cr{MINCOVR}_fr{MINFREQ}_ph{MINPHRED}_outmode000"

samples, = glob_wildcards("fastq/{sample}_R1.fq.gz")

rule all:
    input:
        expand("GATK_Bam/{sample}.gatk.bam",    sample=samples),
        expand("GATK_Bam/{sample}.gatk.bai",    sample=samples),
        expand("Position_Tables/{sample}.gatk_position_table.tab", sample=samples),
        expand("Called/{sample}.gatk_position_variants_"    + CALLED_SUFFIX + ".tab", sample=samples),
        expand("Uncovered/{sample}.gatk_position_uncovered_" + CALLED_SUFFIX + ".tab", sample=samples),


# ---------------------------------------------------------------------------
# Step 1 — Align, sort, deduplicate
# Produces a deduplicated BAM marked temp() so Snakemake deletes it once
# the GATK refinement rule completes.
# ---------------------------------------------------------------------------
rule align:
    input:
        r1 = "fastq/{sample}_R1.fq.gz",
        r2 = "fastq/{sample}_R2.fq.gz",
    output:
        bam = temp("Bam/{sample}.nodup.bam"),
        bai = temp("Bam/{sample}.nodup.bam.bai"),
    params:
        ref        = REF,
        sample_id  = lambda w: w.sample.rsplit("_", 1)[0],
        lib        = lambda w: w.sample.rsplit("_", 1)[-1],
        tmp_prefix = lambda w: f"/tmp/{w.sample}.sort",
    threads: THREADS
    log: "logs/align/{sample}.log"
    shell:
        r"""
        bwa mem -t {threads} \
            -R '@RG\tID:{wildcards.sample}\tSM:{params.sample_id}\tPL:Illumina\tLB:{params.lib}' \
            {params.ref} {input.r1} {input.r2} 2>> {log} \
        | samtools view -@ {threads} -b -T {params.ref} 2>> {log} \
        | samtools sort -@ {threads} -T {params.tmp_prefix} 2>> {log} \
        | samtools rmdup - {output.bam} 2>> {log}
        samtools index -b {output.bam} 2>> {log}
        """


# ---------------------------------------------------------------------------
# Step 2 — GATK3 indel realignment + base quality score recalibration
# Intermediate files (.intervals, .realigned.bam, .grp) are deleted within
# the shell block once the final gatk.bam is written.
# The input nodup.bam is temp() and is deleted by Snakemake after this rule.
# ---------------------------------------------------------------------------
rule gatk_refine:
    input:
        bam = "Bam/{sample}.nodup.bam",
        bai = "Bam/{sample}.nodup.bam.bai",
    output:
        bam = "GATK_Bam/{sample}.gatk.bam",
        bai = "GATK_Bam/{sample}.gatk.bai",
    params:
        ref         = REF,
        known_sites = KNOWN_SITES,
        intervals   = "GATK_Bam/{sample}.gatk.intervals",
        realigned   = "GATK_Bam/{sample}.realigned.bam",
        grp         = "GATK_Bam/{sample}.gatk.grp",
    threads: THREADS
    log: "logs/gatk/{sample}.log"
    shell:
        """
        gatk3 --analysis_type RealignerTargetCreator \
            --reference_sequence {params.ref} \
            --input_file {input.bam} \
            --downsample_to_coverage 10000 \
            --num_threads {threads} \
            --out {params.intervals} 2>> {log}

        gatk3 --analysis_type IndelRealigner \
            --reference_sequence {params.ref} \
            --input_file {input.bam} \
            --defaultBaseQualities 12 \
            --targetIntervals {params.intervals} \
            --noOriginalAlignmentTags \
            --out {params.realigned} 2>> {log}

        gatk3 --analysis_type BaseRecalibrator \
            --reference_sequence {params.ref} \
            --input_file {params.realigned} \
            --knownSites {params.known_sites} \
            --maximum_cycle_value 600 \
            --num_cpu_threads_per_data_thread {threads} \
            --out {params.grp} 2>> {log}

        gatk3 --analysis_type PrintReads \
            --reference_sequence {params.ref} \
            --input_file {params.realigned} \
            --BQSR {params.grp} \
            --num_cpu_threads_per_data_thread {threads} \
            --out {output.bam} 2>> {log}

        rm -f {params.intervals} {params.realigned} {params.grp}
        samtools index -b {output.bam} {output.bai} 2>> {log}
        """


# ---------------------------------------------------------------------------
# Step 3 — BAM → Position Table (replaces TBpile + TBlist)
# Uses pysam directly — no intermediate mpileup file written to disk.
# ---------------------------------------------------------------------------
rule position_table:
    input:
        bam = "GATK_Bam/{sample}.gatk.bam",
        bai = "GATK_Bam/{sample}.gatk.bai",
    output:
        "Position_Tables/{sample}.gatk_position_table.tab",
    params:
        ref      = REF,
        minphred = MINPHRED,
    log: "logs/position_table/{sample}.log"
    script:
        "scripts/bam_to_position_table.py"


# ---------------------------------------------------------------------------
# Step 4 — Position Table → Called variants + Uncovered (replaces TBvariants)
# ---------------------------------------------------------------------------
rule call_variants:
    input:
        "Position_Tables/{sample}.gatk_position_table.tab",
    output:
        variants  = "Called/{sample}.gatk_position_variants_"    + CALLED_SUFFIX + ".tab",
        uncovered = "Uncovered/{sample}.gatk_position_uncovered_" + CALLED_SUFFIX + ".tab",
    params:
        mincovf  = MINCOVF,
        mincovr  = MINCOVR,
        minfreq  = MINFREQ,
        minphred = MINPHRED,
    log: "logs/call_variants/{sample}.log"
    script:
        "scripts/call_variants.R"
