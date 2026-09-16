# Comparative analysis's draft levels (see dependencies/draft_table.tsv) each
# compare samples via MTBseq's own TBjoin step, pointed at a level-specific
# reference genome via MTBseq's --ref flag (io_run_mtbseq()'s `ref`
# parameter) - which MTBseq resolves as <ref>.fasta and <ref>_genes.txt
# under its own installation's var/ref/ (see io_mtbseq_ref_path()), the
# same place the single full-genome reference already has to live for
# io_run_bwa_dedup(). These are static, externally-curated reference data
# (one pair per draft level, plus the full genome) with no way to generate
# them on the fly, so canonical copies ship under dependencies/ in the repo
# and get copied into MTBseq's var/ref/ here, once, the first time each is
# actually needed.

#' Ensure a reference genome (and its MTBseq gene-annotation file) is installed in MTBseq's own var/ref/
#'
#' @param reference_name Base name (no extension) of the reference, as
#'   passed to MTBseq's own `--ref` flag (see `draft_table.tsv`'s
#'   `reference_name` column) - matches `<reference_name>.fasta` and
#'   `<reference_name>_genes.txt` under both `pipeline_dir/dependencies/`
#'   and MTBseq's own `var/ref/`.
#' @param pipeline_dir Path to the root of the tbprism installation.
#' @param env Name of the conda environment MTBseq is installed in (default
#'   `"bioconda"`).
#' @return `NULL`, invisibly. Called for its side effect of copying files
#'   into MTBseq's `var/ref/` directory.
#' @noRd
io_ensure_mtbseq_ref = function(reference_name, pipeline_dir, env = "bioconda") {
  ref_dir = dirname(io_mtbseq_ref_path(reference_name, env = env))
  for (ext in c(".fasta", "_genes.txt")) {
    dest = file.path(ref_dir, paste0(reference_name, ext))
    if (file.exists(dest)) next
    src = file.path(pipeline_dir, "dependencies", paste0(reference_name, ext))
    if (!file.exists(src))
      log_abort(step_name = "MTBseq", msg = paste0(
        "Reference file ", basename(src), " is missing from both ",
        "dependencies/ and MTBseq's own var/ref/ - it must be placed in ",
        "dependencies/ before draft level reference '", reference_name,
        "' can be used."))
    io_create_dirs(ref_dir)
    file.copy(src, dest)
  }
  invisible(NULL)
}
