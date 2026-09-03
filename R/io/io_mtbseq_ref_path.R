# Resolves the exact reference FASTA MTBseq itself aligns/calls against, by
# locating MTBseq's own install directory (which("MTBseq") gives a wrapper
# path, not necessarily the real one - readlink -f resolves it the same way
# MTBseq's own $RealBin does internally) rather than hardcoding a
# conda-prefix path, matching this pipeline's existing
# TB_PRISM_CONDA_BIN-style portability. Returning MTBseq's own bundled copy
# (not a separate copy elsewhere in the pipeline) matters here specifically:
# io_run_bwa_dedup() must align against the identical, already bwa/samtools
# -indexed reference MTBseq's TBpile/TBlist/TBvariants steps expect next,
# so its output is a drop-in replacement for what TBrefine would have
# produced - not a similar-but-different file that would need its own index
# built and its own equivalence re-validated.
#' @noRd
io_mtbseq_ref_path = function(ref_genome, env = "bioconda") {
  res = io_run_external("bash", c("-c", shQuote("dirname $(readlink -f $(which MTBseq))")),
                        env = env, verbose = FALSE)
  if (res$status != 0 || length(res$output) == 0)
    log_abort(step_name = "MTBseq",
             msg = "Could not resolve MTBseq's install directory to locate its reference genome.")
  file.path(trimws(res$output[1]), "var", "ref", ref_genome)
}
