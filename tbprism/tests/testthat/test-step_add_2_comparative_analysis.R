# Regression test for a real bug found on a real master_dir on 2026-09-17:
# SampleID_ALL never got created despite draft-level files existing for
# every sample. Root cause: when every sample in a run is already
# recognized as present (via check_if_already_in_ca() finding their
# symlinked draft-level files resolve back to THIS project's own
# directory - see the "own project dir" check in
# step_add_2_comparative_analysis.R), metadata narrows to zero rows and
# the function used to return early, skipping step 6 (the SampleID_ALL
# write) entirely. If an earlier run had written those files but crashed
# or aborted before ever reaching step 6 itself (a real, confirmed
# occurrence, from before 6363684 fixed a crash inside step 6 on a
# not-yet-existing SampleID_ALL), every later run would recognize the
# files as "already added" and skip step 6 again - forever, since the
# fast path here never gets a chance to run it. Fixed by decoupling "does
# add_2_drafts() need to write anything new" from "should this sample be
# recorded in SampleID_ALL" - the latter now always covers every eligible
# sample, whether its files were written just now or already existed.

test_helper_config = function() {
  master_dir = withr::local_tempdir()
  kraken_dir = withr::local_tempdir()
  file.create(file.path(kraken_dir, "hash.k2d"))
  withr::local_envvar(TB_PRISM_MASTER_DIR = master_dir, TB_PRISM_KRAKEN_DB = kraken_dir)
  load_config(pipeline_dir = system.file(package = "tbprism"))
}

# Sets up project_dir with everything step_add_2_comparative_analysis()
# needs to read for two samples (sampleid file, coverage statistics,
# Position_Tables/Called files), and pre-populates master_dir's
# Comparative_analysis/full_genome/ with symlinks back to those same
# project_dir files - exactly what add_2_drafts() would have produced on
# an earlier, successful add for this same project.
test_helper_preexisting_project = function(config, project_dir) {
  ids = c("S1", "S2")
  libs = c("L1", "L1")

  writeLines(paste(ids, libs, sep = "\t"),
            file.path(project_dir, config$filenames$mtbseq_sampleid))

  stat_dir = file.path(project_dir, config$dirs$mtbseq$statistics)
  dir.create(stat_dir, recursive = TRUE)
  io_write_tsv(
    data.frame(SampleID = ids, LibraryID = libs,
              `(Any) Coverage median` = c(60, 60), check.names = FALSE),
    filename = file.path(stat_dir, config$filenames$mtbseq_statistics))

  postab_dir = file.path(project_dir, config$dirs$mtbseq$position_table)
  called_dir = file.path(project_dir, config$dirs$mtbseq$called)
  dir.create(postab_dir, recursive = TRUE)
  dir.create(called_dir, recursive = TRUE)

  full_genome_dir = file.path(config$dirs$master_dir,
                              config$dirs$all$comperative_analysis$topdir,
                              config$dirs$all$comperative_analysis$draftdirs$full_genome)
  dir.create(file.path(full_genome_dir, config$dirs$mtbseq$position_table), recursive = TRUE)
  dir.create(file.path(full_genome_dir, config$dirs$mtbseq$called), recursive = TRUE)

  for (i in seq_along(ids)) {
    full_id = paste(ids[i], libs[i], sep = "_")
    postab = file.path(postab_dir, paste0(full_id, ".gatk_position_table.tab"))
    variant = file.path(called_dir, paste0(full_id, ".gatk_position_variants_cf4_cr4_fr75_ph4_outmode000.tab"))
    uncovered = file.path(called_dir, paste0(full_id, ".gatk_position_uncovered_cf4_cr4_fr75_ph4_outmode000.tab"))
    file.create(postab, variant, uncovered)

    # Symlinks back to project_dir, matching io_import_files(mode="symlink")
    # exactly - check_if_already_in_ca() resolves these to find the origin
    # project directory.
    file.symlink(postab, file.path(full_genome_dir, config$dirs$mtbseq$position_table, basename(postab)))
    file.symlink(variant, file.path(full_genome_dir, config$dirs$mtbseq$called, basename(variant)))
    file.symlink(uncovered, file.path(full_genome_dir, config$dirs$mtbseq$called, basename(uncovered)))
  }
  ids
}

test_that("step_add_2_comparative_analysis still records already-present samples in SampleID_ALL", {
  config = test_helper_config()
  pipeline_dir = system.file(package = "tbprism")
  draft_table = io_read_table(file.path(pipeline_dir, "dependencies", "draft_table.tsv"))
  project_dir = withr::local_tempdir()
  ids = test_helper_preexisting_project(config, project_dir)

  sampleidall_file = file.path(config$dirs$master_dir,
                               config$dirs$all$comperative_analysis$topdir,
                               config$filenames$all_sample_ids)
  expect_false(file.exists(sampleidall_file))

  log = local_log_capture()
  step_add_2_comparative_analysis(config, draft_table, pipeline_dir, project_dir)

  expect_true(any(grepl("already added to comparative analysis", log())))
  expect_true(file.exists(sampleidall_file))
  recorded = io_read_table(sampleidall_file, header = FALSE)
  expect_equal(sort(recorded$V1), sort(ids))
})
