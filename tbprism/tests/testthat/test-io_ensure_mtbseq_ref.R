# io_mtbseq_ref_path() requires a real MTBseq CLI installation (not
# guaranteed available, e.g. in CI) and has no TB_PRISM_REFERENCE_DATA-style
# override, unlike io_bundled_data_path() - so it's mocked here (the one
# place in this test suite that does) to point at a writable temp
# directory standing in for MTBseq's own var/ref/, rather than skipping
# these tests entirely or requiring a real MTBseq install to run them.

test_that("io_ensure_mtbseq_ref copies a reference from dependencies/ into MTBseq's var/ref when missing", {
  pipeline_dir = withr::local_tempdir()
  dir.create(file.path(pipeline_dir, "dependencies"))
  writeLines("fake fasta", file.path(pipeline_dir, "dependencies", "test_ref.fasta"))
  writeLines("fake genes", file.path(pipeline_dir, "dependencies", "test_ref_genes.txt"))

  fake_var_ref = withr::local_tempdir()
  testthat::local_mocked_bindings(
    io_mtbseq_ref_path = function(ref_genome, env = "bioconda") file.path(fake_var_ref, ref_genome)
  )

  io_ensure_mtbseq_ref("test_ref", pipeline_dir = pipeline_dir)

  expect_true(file.exists(file.path(fake_var_ref, "test_ref.fasta")))
  expect_true(file.exists(file.path(fake_var_ref, "test_ref_genes.txt")))
})

test_that("io_ensure_mtbseq_ref finds a reference under dependencies/draft_genomes/ too", {
  # The five draft-level reference pairs live under dependencies/draft_genomes/
  # (the full-genome one stays directly under dependencies/, alongside
  # ref_genome - see io_ensure_mtbseq_ref.R's own comment) - both locations
  # need to be searched.
  pipeline_dir = withr::local_tempdir()
  dir.create(file.path(pipeline_dir, "dependencies", "draft_genomes"), recursive = TRUE)
  writeLines("fake fasta", file.path(pipeline_dir, "dependencies", "draft_genomes", "test_ref.fasta"))
  writeLines("fake genes", file.path(pipeline_dir, "dependencies", "draft_genomes", "test_ref_genes.txt"))

  fake_var_ref = withr::local_tempdir()
  testthat::local_mocked_bindings(
    io_mtbseq_ref_path = function(ref_genome, env = "bioconda") file.path(fake_var_ref, ref_genome)
  )

  io_ensure_mtbseq_ref("test_ref", pipeline_dir = pipeline_dir)

  expect_true(file.exists(file.path(fake_var_ref, "test_ref.fasta")))
  expect_true(file.exists(file.path(fake_var_ref, "test_ref_genes.txt")))
})

test_that("io_ensure_mtbseq_ref does nothing when the reference already exists in var/ref", {
  fake_var_ref = withr::local_tempdir()
  writeLines("already there", file.path(fake_var_ref, "test_ref.fasta"))
  writeLines("already there", file.path(fake_var_ref, "test_ref_genes.txt"))
  testthat::local_mocked_bindings(
    io_mtbseq_ref_path = function(ref_genome, env = "bioconda") file.path(fake_var_ref, ref_genome)
  )

  # pipeline_dir deliberately has no dependencies/ directory at all - if
  # this tried to copy anything, it would error; not erroring confirms it
  # correctly recognized the file as already present and skipped it.
  pipeline_dir = withr::local_tempdir()
  expect_no_error(io_ensure_mtbseq_ref("test_ref", pipeline_dir = pipeline_dir))
})

test_that("io_ensure_mtbseq_ref aborts clearly when a reference is missing from both places", {
  fake_var_ref = withr::local_tempdir()
  testthat::local_mocked_bindings(
    io_mtbseq_ref_path = function(ref_genome, env = "bioconda") file.path(fake_var_ref, ref_genome)
  )
  pipeline_dir = withr::local_tempdir()

  log = local_log_capture()
  expect_error(io_ensure_mtbseq_ref("nowhere_ref", pipeline_dir = pipeline_dir))
  expect_true(any(grepl("is missing from", log())))
})
