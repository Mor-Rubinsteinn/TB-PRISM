# TB-PRISM: bundles every external tool dependency (MTBseq, Kraken2,
# Trimmomatic, FastQC, MultiQC, Snakemake + bwa/samtools/bcftools/freebayes/
# snpeff, R itself) so nothing needs to be installed separately - only a
# Kraken2 database, the H37Rv reference, and the WHO resistance catalog
# (real data, not shippable in an image) need to be supplied at runtime.
#
# Two kinds of environment, matching dependencies/conda_env.yaml exactly:
#  - base: everything the R code expects to find directly on PATH with no
#    `conda run` wrapper at all (R itself, every R package dependency,
#    kraken2, trimmomatic, fastqc, bwa/samtools/bcftools/freebayes/htslib,
#    snpeff) - see io_run_fastqc()/io_run_kraken2()/io_run_trimmomatic()
#    and the Snakefile's own shell: blocks, none of which pass an `env=`.
#  - bioconda / multiqc / snakemake: named envs the R code invokes
#    explicitly via `conda run -n <env>` (io_run_mtbseq(), io_run_multiqc(),
#    io_run_snakemake()) - kept separate because they have real, deliberate
#    version pins that would conflict with base (in particular, MTBseq
#    needs samtools 1.6, which io_run_bwa_dedup()'s own docs record a real
#    reproduced quirk against - base's newer samtools would silently break
#    that, see envs/bioconda.yml).
FROM continuumio/miniconda3:24.9.2-0

# Build deps for R packages with native code (vcfR, Biostrings, data.table,
# stringr, xml2, ...) - matches what's installed on the machine this was
# developed/verified against. libuv is deliberately NOT here as
# libuv1-dev: the conda-provided compiler toolchain used below only
# searches conda's own include paths (-isystem /opt/conda/include), never
# /usr/include, so an apt-installed libuv1-dev's headers are invisible to
# it - confirmed directly (apt's uv.h present, pkg-config finding it fine,
# and the R package `fs` still failing to compile with "uv.h: No such file
# or directory"). It's installed via conda instead, below.
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    libcurl4-openssl-dev \
    libxml2-dev \
    libssl-dev \
    zlib1g-dev \
    libbz2-dev \
    liblzma-dev \
    libglpk-dev \
    git \
    && rm -rf /var/lib/apt/lists/*

# mamba, not conda, for every install below: conda's own ("classic") solver
# is not just slower but can pathologically hang for hours on specs
# touching the full bioconda+conda-forge history (reproduced directly while
# developing this - a dry-run solve of envs/bioconda.yml alone ran 12+
# hours with no progress before being killed). mamba's solver doesn't have
# this failure mode.
#
# Pinned, together with conda itself and its plugins, to the versions in the
# image verified on 2026-11-26. Installing mamba upgrades conda and pulls in
# these plugins; unpinned, it got conda 26.10 with plugins that conda no
# longer supports, and every later conda command failed with "module
# 'conda.plugins' has no attribute 'CondaPreCommand'" (from 2026-11-19 on).
RUN conda install -n base -y -c conda-forge \
        mamba=2.9.0 \
        conda=26.7.2 \
        conda-libmamba-solver=26.7.0 \
        conda-pypi=0.12.0 \
        conda-rattler-solver=0.1.1 \
        conda-self=0.2.1 \
        conda-lockfiles=0.2.1 \
        conda-index=0.13.0 \
    && conda clean -afy

# --- base env: R + everything expected directly on PATH ---
# Versions are pinned to the exact set that mamba resolved together in the
# image verified on 2026-11-09 (r-base 4.4.3, kraken2 2.17.1, fastqc 0.12.1,
# bwa 0.7.19, samtools 1.24, bcftools 1.24, freebayes 1.3.10, htslib 1.24,
# snpeff 5.4.0c; python is only pinned to 3.12, as r-base needs), so a
# rebuild gives the same tools and a published result can name them. They
# are NOT the versions of the one machine this was first developed on
# (pinning those didn't solve here: e.g. samtools=1.13 needs an old ncurses
# that conflicts with a modern Python) - they are simply what this image
# resolved to. When bumping one, bump it deliberately and update
# docs/TOOLS.md. None of these is load-bearing the way MTBseq's samtools
# 1.6 is (see the bioconda env note above) - nothing in the R code or the
# Snakefile depends on a specific point version of any of them.
#
# trimmomatic is deliberately NOT here: its bioconda build is pinned to
# Python <=3.9, which conflicts with base's Python 3.12 (confirmed by
# mamba's own solver - "trimmomatic =0.39 requires python =* but there are
# no viable options" once python=3.12 is also pinned) - the same class of
# conflict as above, except unpinning trimmomatic itself doesn't help,
# since every version of it shares that old-Python constraint. It gets its
# own env below instead, with its bin/ added directly to PATH -
# functionally the same "just resolvable on PATH, no conda run" contract
# as everything else here, without dragging its old Python pin into base.
RUN mamba install -n base -y -c conda-forge -c bioconda \
    r-base=4.4.3 \
    python=3.12 \
    libuv \
    kraken2=2.17.1 \
    fastqc=0.12.1 \
    bwa=0.7.19 \
    samtools=1.24 \
    bcftools=1.24 \
    freebayes=1.3.10 \
    htslib=1.24 \
    snpeff=5.4.0c \
    && conda clean -afy

# bioconda's snpeff package installs its launcher as `snpEff` (capital E) -
# the Snakefile's `annotation` rule calls lowercase `snpeff` (confirmed via
# `grep` against snakefiles/Snakefile), matching how this pipeline's own
# reference machine has it installed (a differently-cased wrapper, not from
# this conda package). A symlink is the right fix here, not editing the
# Snakefile to chase one distributor's casing choice.
RUN ln -s /opt/conda/bin/snpEff /opt/conda/bin/snpeff

# --- bioconda / multiqc / snakemake envs, invoked via `conda run -n` ---
COPY envs/bioconda.yml envs/multiqc.yml envs/snakemake.yml /tmp/envs/
RUN mamba env create -f /tmp/envs/bioconda.yml \
    && mamba env create -f /tmp/envs/multiqc.yml \
    && mamba env create -f /tmp/envs/snakemake.yml \
    && conda clean -afy

# --- trimmomatic: isolated env (see note above), exposed on PATH ---
RUN mamba create -n trimmomatic -y -c bioconda -c conda-forge trimmomatic=0.39 \
    && conda clean -afy
ENV PATH="/opt/conda/envs/trimmomatic/bin:${PATH}"

# bioconda's trimmomatic package provides a single unified `trimmomatic`
# launcher (PE/SE mode picked via its first CLI argument), not the
# `TrimmomaticPE`/`TrimmomaticSE` pair the standalone Trimmomatic
# distribution ships - which is what io_run_trimmomatic() actually invokes
# (it calls "TrimmomaticPE" directly with no separate "PE" argument,
# exactly matching the standalone distribution's own convention). This
# wrapper reproduces that convention on top of the unified launcher,
# mirroring what the standalone TrimmomaticPE script itself does
# (`java -jar trimmomatic.jar PE "$@"`).
RUN printf '#!/bin/sh\nexec trimmomatic PE "$@"\n' > /opt/conda/envs/trimmomatic/bin/TrimmomaticPE \
    && chmod +x /opt/conda/envs/trimmomatic/bin/TrimmomaticPE

# SnpEff's genome database isn't part of the conda package.
RUN snpeff download -v Mycobacterium_tuberculosis_h37rv

# --- tbprism's R dependencies ---
# Only DESCRIPTION is copied here (not the full repo) so this slow,
# compilation-heavy layer (Biostrings, ShortRead, vcfR, data.table, fs, ...)
# only re-runs when the dependency list itself changes - not on every
# commit, which is what copying the whole repo first would cause (COPY .
# below would invalidate every layer after it, this one included, on a
# docs-only change).
#
# BiocManager, not just remotes: Biostrings/ShortRead (tbprism's two
# Bioconductor Imports, per DESCRIPTION's biocViews) aren't on CRAN, so
# without BiocManager's repos configured, remotes::install_deps()/
# install_local() silently only look at CRAN and fail with "dependencies
# 'Biostrings', 'fs', 'ShortRead' are not available" (reproduced directly)
# - README's own install instructions never mention this because every
# machine this was previously run/verified on already had it configured
# some other way (e.g. an Rprofile), which a fresh image obviously doesn't.
COPY tbprism/DESCRIPTION /tmp/tbprism-deps/DESCRIPTION
RUN Rscript -e 'install.packages(c("remotes", "BiocManager"), repos = "https://cloud.r-project.org"); \
    options(repos = BiocManager::repositories()); \
    remotes::install_deps("/tmp/tbprism-deps", dependencies = TRUE)'

# --- tbprism itself ---
# dependencies = FALSE: already satisfied by the layer above, and skipping
# the check here means a change to any file other than DESCRIPTION doesn't
# pay the dependency-resolution cost again.
ENV TB_PRISM_DIR=/opt/tbprism
WORKDIR ${TB_PRISM_DIR}
COPY . ${TB_PRISM_DIR}
RUN Rscript -e 'options(repos = BiocManager::repositories()); \
    remotes::install_local("tbprism", dependencies = FALSE, upgrade = "never")'
# The command-line entry point (`tbprism --help`), on PATH.
RUN ln -s "$(Rscript -e 'cat(system.file("bin", "tbprism", package = "tbprism"))')" /usr/local/bin/tbprism

# Index the bundled H37Rv reference that the resistance step (freebayes)
# and the smoke test use (bwa) now, while still root. The pipeline runs as
# the data's owner, not root (see the entrypoint below), and couldn't write
# these index files next to the reference inside the installed package.
RUN REF="$(Rscript -e 'cat(tbprism:::io_bundled_data_path("M._tuberculosis_H37Rv_2015-11-13.fasta"))')" \
    && samtools faidx "$REF" \
    && bwa index "$REF" 2> /dev/null

# TB_PRISM_CONDA_BIN: base's own conda, always resolvable regardless of
# whether a login shell would have sourced `conda init`'s PATH additions
# (see io_run_external()'s docs on exactly this failure mode under RStudio
# Server - the same fix applies here).
ENV TB_PRISM_CONDA_BIN=/opt/conda/bin/conda

# Comparative analysis's draft-level reference genomes (dependencies/
# draft_table.tsv's reference_name column) need to be installed into
# MTBseq's own var/ref/ before comparative analysis/cluster detection can
# use them - see io_ensure_mtbseq_ref(). Doing that here, once, at build
# time while still root, means it never needs write access to var/ref/ at
# runtime - relevant once `docker run --user "$(id -u):$(id -g)"` is used
# (see README) so files the pipeline creates on a bind mount are owned by
# the invoking host user rather than root. io_ensure_mtbseq_ref() itself
# skips a reference already present (the base H37Rv one ships as part of
# MTBseq's own conda package already, indexed for bwa/samtools - this
# never touches that file, only the draft-level ones which don't).
RUN Rscript -e ' \
    library(tbprism); \
    draft_table = tbprism:::io_read_table(file.path(Sys.getenv("TB_PRISM_DIR"), "dependencies", "draft_table.tsv")); \
    for (r in draft_table$reference_name) tbprism:::io_ensure_mtbseq_ref(r, pipeline_dir = Sys.getenv("TB_PRISM_DIR"))'

# master_dir (the persistent, cross-run data store: reference genome,
# resistance catalogs, comparative-analysis pool) and each run's
# project_dir are real, growing data - never baked into the image. Mount
# both at `docker run` time; TB_PRISM_MASTER_DIR is left unset here
# deliberately so an unconfigured container fails loudly (see
# dependencies/dirs.yml's own master_dir placeholder for the same
# reasoning) rather than silently pointing nowhere.
#
# Writable by everyone (with the sticky bit, like /tmp): the entrypoint
# below runs the pipeline as the data's owner, not root, and /data/project
# is the default working directory, where a step run without a project
# directory (build_mst, remove_sample) writes its log.
RUN mkdir -p /data/master_dir /data/project && chmod 1777 /data/master_dir /data/project
VOLUME ["/data/master_dir", "/data/project"]
WORKDIR /data/project

# Runs the container's command as the owner of the mounted master_dir (or
# TB_PRISM_UID/TB_PRISM_GID), not as root, with umask 0002, so files the
# pipeline creates on the host belong to that user and their group and are
# group-writable. See scripts/docker_entrypoint.sh.
RUN chmod 755 ${TB_PRISM_DIR}/scripts/docker_entrypoint.sh
ENTRYPOINT ["/opt/tbprism/scripts/docker_entrypoint.sh"]
CMD ["/bin/bash"]
