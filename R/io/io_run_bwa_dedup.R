#' Align one sample with bwa mem and remove duplicates, skipping GATK refinement entirely
#'
#' A from-scratch replacement for MTBseq's `TBbwa` + `TBrefine` steps.
#' Mirrors `TBbwa.pm`'s own alignment/dedup logic (same read-group format,
#' `samtools sort`/`index`/`rmdup`/`index`) so the alignment and
#' deduplication themselves are unchanged from what MTBseq would produce -
#' the only deliberate difference is that GATK3 indel realignment, base
#' recalibration, and `PrintReads` (`TBrefine`, MTBseq's single slowest
#' step) are skipped entirely, not reimplemented. This is a
#' scientific-equivalence decision as much as a performance one: compare
#' variant/lineage calls with and without it on real data before relying on
#' this for anything but validation.
#'
#' Unlike `TBbwa.pm` (which writes an intermediate `.sam` file, then a
#' separate unsorted `.bam`), `bwa mem` is piped directly into
#' `samtools sort` in one `bash -c` invocation (`set -o pipefail` so a
#' failure in either half fails the whole call, not just the last one in
#' the pipe). This isn't just an optimization: on the samtools 1.6 build
#' this pipeline runs against, writing bwa mem's output to an intermediate
#' `.sam` file reproducibly leaves one trailing blank line at EOF that
#' `samtools view`/`sort` then reads back as a parse error ("truncated
#' file") - confirmed by reproducing it with the exact same reference and
#' reads both through this package and by hand on the command line, and
#' confirmed absent when the same bytes are piped directly instead of
#' round-tripped through a file.
#'
#' The final deduplicated, sorted, indexed bam is written directly as
#' `<id>_<lib>.gatk.bam` - the filename MTBseq's own `TBpile` step expects
#' in `GATK_Bam/` - so `MTBseq --step TBpile` (and everything after it) can
#' run completely unmodified against this function's output, unaware that
#' GATK refinement never happened.
#'
#' Every intermediate file is written under a `.tmp`-prefixed name in
#' `output_dir`, and only the final bam/index are renamed into place once
#' every step has actually succeeded, matching the atomic temp-then-rename
#' pattern in [io_run_trimmomatic()] - MTBseq's own step-completion checks
#' only verify that `<id>_<lib>.gatk.bam` *exists*, so a process killed
#' mid-alignment must never leave a partial file sitting at that path.
#'
#' @param id Sample ID.
#' @param lib Library number.
#' @param r1,r2 Paths to the trimmed paired-end FASTQ files.
#' @param ref Full path to the (already bwa- and samtools-indexed)
#'   reference FASTA.
#' @param output_dir Directory the final `<id>_<lib>.gatk.bam` (and `.bai`)
#'   are written into - MTBseq's `GATK_Bam` directory.
#' @param n_cores Number of threads to pass to bwa/samtools; only passed if
#'   greater than 1.
#' @param env Name of the conda environment bwa/samtools are installed in
#'   (default `"bioconda"`, the same environment MTBseq itself runs in).
#' @param step_name Name of the calling pipeline step, used to label any
#'   abort message.
#' @return The path of the final bam file, invisibly.
#' @noRd
io_run_bwa_dedup = function(id,
                            lib,
                            r1,
                            r2,
                            ref,
                            output_dir,
                            n_cores = 1,
                            env = "bioconda",
                            step_name = "BWA alignment (GATK refinement skipped)") {
  full_id = paste(id, lib, sep = "_")
  n_cores = suppressWarnings(as.integer(n_cores))
  use_threads = length(n_cores) > 0 && !is.na(n_cores) && n_cores > 1

  tmp_sorted = file.path(output_dir, paste0(full_id, ".tmp.sorted.bam"))
  tmp_nodup  = file.path(output_dir, paste0(full_id, ".tmp.nodup.bam"))
  final_bam  = file.path(output_dir, paste0(full_id, ".gatk.bam"))
  tmp_files  = c(tmp_sorted, paste0(tmp_sorted, ".bai"),
                tmp_nodup, paste0(tmp_nodup, ".bai"))

  run_or_abort = function(cmd, args) {
    res = io_run_external(cmd, args, env = env)
    if (res$status != 0) {
      unlink(tmp_files)
      log_abort(step_name = step_name,
               msg = paste0("command failed: ", res$cmd_str, "\n",
                            paste(res$output, collapse = "\n")))
    }
    res
  }

  # Read group uses a literal "\t" (backslash + t, two characters, not a
  # tab) - bwa's own -R parser splits the string on that literally, the
  # same way MTBseq's TBbwa.pm builds this exact read-group string.
  read_group = paste0("@RG\\tID:", full_id, "\\tSM:", id,
                      "\\tPL:Illumina\\tLB:", lib)

  # 1-3. Align with bwa mem and sort by coordinate in one pipe (see
  # details above for why this must be piped rather than round-tripped
  # through an intermediate .sam/.bam file on this samtools build).
  # sort_prefix uses tempfile() (rather than a fixed name derived from
  # full_id) so two concurrent invocations for the same sample can never
  # collide on samtools' own temporary chunk files. "set -o pipefail" so
  # a bwa mem failure fails the whole call, not just whatever samtools
  # sort made of a truncated input stream.
  sort_prefix = tempfile(pattern = paste0(full_id, ".sort."))
  pipe_cmd = paste("bwa mem", if (use_threads) paste("-t", n_cores),
                   "-R", shQuote(read_group), shQuote(ref), shQuote(r1), shQuote(r2),
                   "|", "samtools sort", if (use_threads) paste("-@", n_cores),
                   "-T", shQuote(sort_prefix), "-o", shQuote(tmp_sorted), "-")
  run_or_abort("bash", c("-c", shQuote(paste("set -o pipefail;", pipe_cmd))))

  # 4. Index (matches TBbwa.pm's own sequence; not strictly required by
  # the rmdup call below, but kept for parity with MTBseq's own steps).
  run_or_abort("samtools", c("index", "-b", shQuote(tmp_sorted)))

  # 5. Remove PCR duplicates.
  run_or_abort("samtools", c("rmdup", shQuote(tmp_sorted), shQuote(tmp_nodup)))

  # 6. Re-index the deduplicated bam.
  run_or_abort("samtools", c("index", "-b", shQuote(tmp_nodup)))

  # Only now, with every step above having actually succeeded, rename the
  # deduplicated bam into the "*.gatk.bam" name TBpile expects (GATK
  # refinement is skipped, not run) - see the atomic temp-then-rename note
  # above.
  file.rename(tmp_nodup, final_bam)
  file.rename(paste0(tmp_nodup, ".bai"), sub("\\.bam$", ".bai", final_bam))
  unlink(c(tmp_sorted, paste0(tmp_sorted, ".bai")))

  invisible(final_bam)
}
