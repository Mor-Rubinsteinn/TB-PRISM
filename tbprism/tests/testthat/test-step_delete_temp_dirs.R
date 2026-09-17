# Regression test for a real, confusing experience running the pipeline in
# Docker on 2026-09-17: with delete_temp_dirs_policy left at its default
# ("ask_user"), the confirmation prompt used raw readline() directly
# (unlike every other interactive decision point in this codebase, which
# goes through the shared ask_user() helper) - in a non-interactive
# session readline() doesn't block, it returns "" immediately, which
# looked exactly like the user had been asked and said "no": a silent
# "Deletion cancelled" with no indication anything unusual happened. Fixed
# by detecting the non-interactive case explicitly and logging a clear
# warning naming the fix (set delete_temp_dirs_policy to "auto_confirm" or
# "skip") instead of silently guessing "no" - directories are still left
# in place either way (the safe default for something this hard to undo),
# so behavior is unchanged, only the visibility of why.
#
# project_dir is created directly inside each test_that() block, not via a
# shared helper function - withr::local_tempdir() registers its cleanup in
# its caller's frame by default, so calling it from a nested helper
# function would clean the tempdir up as soon as that helper returns,
# before the test body ever uses it.

test_that("ask_user policy in a non-interactive session logs a clear warning and leaves directories in place", {
  project_dir = withr::local_tempdir()
  for (d in c("snakemake_logs", "Mpileup", "Bam", "GATK_Bam"))
    dir.create(file.path(project_dir, d))
  config = list(parameters = list(delete_temp_dirs_policy = "ask_user"))

  log = local_log_capture()
  step_delete_temp_dirs(config, project_dir = project_dir)

  expect_true(dir.exists(file.path(project_dir, "Bam")))
  expect_true(any(grepl("nobody can actually answer", log())))
  expect_true(any(grepl("auto_confirm", log())))
})

test_that("an unset policy behaves the same as explicit ask_user", {
  project_dir = withr::local_tempdir()
  for (d in c("snakemake_logs", "Mpileup", "Bam", "GATK_Bam"))
    dir.create(file.path(project_dir, d))
  config = list(parameters = list(delete_temp_dirs_policy = NULL))

  log = local_log_capture()
  step_delete_temp_dirs(config, project_dir = project_dir)

  expect_true(dir.exists(file.path(project_dir, "Bam")))
  expect_true(any(grepl("nobody can actually answer", log())))
})

test_that("auto_confirm deletes the directories without any prompt", {
  project_dir = withr::local_tempdir()
  for (d in c("snakemake_logs", "Mpileup", "Bam", "GATK_Bam"))
    dir.create(file.path(project_dir, d))
  config = list(parameters = list(delete_temp_dirs_policy = "auto_confirm"))

  step_delete_temp_dirs(config, project_dir = project_dir)

  expect_false(dir.exists(file.path(project_dir, "Bam")))
  expect_false(dir.exists(file.path(project_dir, "GATK_Bam")))
})

test_that("skip leaves the directories in place without logging the non-interactive warning", {
  project_dir = withr::local_tempdir()
  for (d in c("snakemake_logs", "Mpileup", "Bam", "GATK_Bam"))
    dir.create(file.path(project_dir, d))
  config = list(parameters = list(delete_temp_dirs_policy = "skip"))

  log = local_log_capture()
  step_delete_temp_dirs(config, project_dir = project_dir)

  expect_true(dir.exists(file.path(project_dir, "Bam")))
  expect_false(any(grepl("nobody can actually answer", log())))
})

test_that("an unrecognized policy value warns once and falls back to ask_user's non-interactive behavior", {
  project_dir = withr::local_tempdir()
  for (d in c("snakemake_logs", "Mpileup", "Bam", "GATK_Bam"))
    dir.create(file.path(project_dir, d))
  config = list(parameters = list(delete_temp_dirs_policy = "not_a_real_policy"))

  log = local_log_capture()
  step_delete_temp_dirs(config, project_dir = project_dir)

  expect_true(dir.exists(file.path(project_dir, "Bam")))
  expect_true(any(grepl("Unknown delete_temp_dirs_policy", log())))
  expect_true(any(grepl("nobody can actually answer", log())))
})
