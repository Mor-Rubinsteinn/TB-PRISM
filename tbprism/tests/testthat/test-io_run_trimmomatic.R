# Regression test for a bug found running the real pipeline on 2026-08-30:
# Trimmomatic wrote its four output files directly to their final paths,
# so a process interruption mid-run left a truncated (but still existing)
# file there. step_quality_trim()'s "already trimmed" check only verifies
# these files *exist*, not that they're valid, so the corrupt leftover
# was silently treated as done and never regenerated - MTBseq then
# crashed on that sample with a mismatched R1/R2 read count and no
# explanation pointing back at the real cause.

make_fastq_pair = function(dir, n = 20, len = 50) {
  bases = c("A", "C", "G", "T")
  # varied (not uniform) quality characters - Trimmomatic needs some
  # variance in the quality string to auto-detect phred33 vs phred64
  # encoding, and errors out ("Unable to detect quality encoding") on a
  # file where every quality character is identical
  quality_chars = strsplit("#%&()*+,-./0123456789:;<=>?@ABCDEFGHI", "")[[1]]
  set.seed(1)
  seqs1 = replicate(n, paste(sample(bases, len, replace = TRUE), collapse = ""))
  seqs2 = replicate(n, paste(sample(bases, len, replace = TRUE), collapse = ""))
  qual1 = replicate(n, paste(sample(quality_chars, len, replace = TRUE), collapse = ""))
  qual2 = replicate(n, paste(sample(quality_chars, len, replace = TRUE), collapse = ""))

  r1_lines = as.vector(rbind(paste0("@READ", seq_len(n), "/1"), seqs1, "+", qual1))
  r2_lines = as.vector(rbind(paste0("@READ", seq_len(n), "/2"), seqs2, "+", qual2))

  r1 = file.path(dir, "raw_R1.fq.gz")
  r2 = file.path(dir, "raw_R2.fq.gz")
  con1 = gzfile(r1, "w"); writeLines(r1_lines, con1); close(con1)
  con2 = gzfile(r2, "w"); writeLines(r2_lines, con2); close(con2)
  list(r1 = r1, r2 = r2)
}

test_that("io_run_trimmomatic produces valid, correctly-named output with no leftover temp files", {
  skip_if_not(nzchar(Sys.which("TrimmomaticPE")), "TrimmomaticPE not available")

  td = withr::local_tempdir()
  outdir = file.path(td, "out")
  dir.create(outdir)
  fq = make_fastq_pair(td)

  sample_info = data.frame(ID = "TESTSAMPLE", LibNumber = "L1",
                           R1_raw_file = fq$r1, R2_raw_file = fq$r2,
                           stringsAsFactors = FALSE)
  input_files = c(fq$r1, fq$r2)
  trim_param = list(MINLEN = 10)

  io_run_trimmomatic(input_files = input_files, output_dir = outdir,
                     sample_info = sample_info, trim_param = trim_param,
                     n_cores = 1, step_name = "test")

  final_files = file.path(outdir, paste0("TESTSAMPLE_L1", c("_1P", "_1U", "_2P", "_2U"), ".fq.gz"))
  expect_true(all(file.exists(final_files)))
  expect_false(any(grepl("tmp", list.files(outdir))))
  for (f in final_files)
    expect_equal(system2("gzip", c("-t", shQuote(f)), stdout = TRUE, stderr = TRUE), character(0))
})

test_that("io_run_trimmomatic cleans up temp files and leaves nothing behind on failure", {
  skip_if_not(nzchar(Sys.which("TrimmomaticPE")), "TrimmomaticPE not available")

  td = withr::local_tempdir()
  outdir = file.path(td, "out")
  dir.create(outdir)

  # not valid fastq/gzip content - TrimmomaticPE will fail on these
  bad_r1 = file.path(td, "bad_R1.fq.gz")
  bad_r2 = file.path(td, "bad_R2.fq.gz")
  writeLines("not a fastq file", bad_r1)
  writeLines("not a fastq file", bad_r2)

  sample_info = data.frame(ID = "BADSAMPLE", LibNumber = "L1",
                           R1_raw_file = bad_r1, R2_raw_file = bad_r2,
                           stringsAsFactors = FALSE)
  trim_param = list(MINLEN = 10)

  expect_error(
    suppressWarnings(io_run_trimmomatic(input_files = c(bad_r1, bad_r2), output_dir = outdir,
                                        sample_info = sample_info, trim_param = trim_param,
                                        n_cores = 1, step_name = "test"))
  )

  expect_length(list.files(outdir), 0)
})
