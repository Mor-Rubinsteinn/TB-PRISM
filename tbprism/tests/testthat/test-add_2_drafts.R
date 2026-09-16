# Regression tests for a real crash found running the pipeline in a Docker
# container on 2026-09-16: the "Comparative analysis" step symlinked files
# into full_genome/ successfully but then crashed on every other draft
# level (draft_lineage, draft_300SNPs, ...) with a confusing, low-level
# "invalid 'description' argument" - each draft level's SNP-positions file
# (externally-curated reference data with no sensible default, unlike the
# per-sample files this step writes) had never been placed there, and
# io_read_table() was called on a zero-length filename as a result.
#
# sampleID has 0 rows in every test below: add_2_drafts() runs its
# draft-level checks (missing-SNP-positions abort, directory creation)
# unconditionally before its per-sample loop, so these behaviors can be
# exercised without needing real MTBseq-format position-table/variant/
# uncovered file contents.

empty_sampleID = data.frame(
  ID = character(), LibNumber = character(),
  postabfile = character(), variantfile = character(), ucfile = character()
)

test_that("add_2_drafts aborts clearly when a draft level's SNP positions file is missing", {
  ca_dir = withr::local_tempdir()
  full_dir = file.path(ca_dir, "full_genome")
  dir.create(full_dir, recursive = TRUE)
  draft_dir = file.path(ca_dir, "draft_lineage")
  dir.create(draft_dir)

  log = local_log_capture()
  expect_error(
    add_2_drafts(
      draftdirs = c(full_dir, draft_dir),
      sampleID = empty_sampleID,
      snp_pos_pattern = "SNP_positions_?[A-Za-z0-9]+.tab",
      import_mode = "copy",
      subdirs = c(postab_dir = "Position_Tables", called_dir = "Called"),
      ambigous_file = "ambiguous.tab",
      n_cores = 1
    )
  )
  expect_true(any(grepl("No SNP positions file", log())))
  expect_true(any(grepl(draft_dir, log(), fixed = TRUE)))
})

test_that("add_2_drafts creates a draft level's Position_Tables/Called subdirectories", {
  ca_dir = withr::local_tempdir()
  full_dir = file.path(ca_dir, "full_genome")
  dir.create(full_dir, recursive = TRUE)
  draft_dir = file.path(ca_dir, "draft_lineage")
  dir.create(draft_dir)
  writeLines(as.character(1:10), file.path(draft_dir, "SNP_positions_lineage.tab"))

  add_2_drafts(
    draftdirs = c(full_dir, draft_dir),
    sampleID = empty_sampleID,
    snp_pos_pattern = "SNP_positions_?[A-Za-z0-9]+.tab",
    import_mode = "copy",
    subdirs = c(postab_dir = "Position_Tables", called_dir = "Called"),
    ambigous_file = "ambiguous.tab",
    n_cores = 1
  )

  expect_true(dir.exists(file.path(draft_dir, "Position_Tables")))
  expect_true(dir.exists(file.path(draft_dir, "Called")))
})
