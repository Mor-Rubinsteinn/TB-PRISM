# Regression test for a real, confusing experience running the pipeline in
# Docker on 2026-09-17: with delete_temp_dirs_policy left at its default
# ("ask_user"), the confirmation prompt used raw readline() directly
# (unlike every other interactive decision point in this codebase, which
# goes through the shared ask_user() helper) - in a non-interactive
# session readline() doesn't block, it returns "" immediately, which
# looked exactly like the user had been asked and said "no": a silent
# "Deletion cancelled" with no indication anything unusual happened. Fixed
# by detecting the "nobody answered" case explicitly (via read_yes_no(),
# which reads the real process stdin rather than readline()) and logging
# a clear warning naming the fix (set delete_temp_dirs_policy to
# "auto_confirm" or "skip") instead of silently guessing "no" - directories
# are still left in place either way (the safe default for something this
# hard to undo), so behavior is unchanged when nobody answers, only the
# visibility of why; when a real docker run -i answer does come through,
# it's now honored (see test-ask_user.R's own notes on why real stdin is
# never touched in tests here, only mocked).
#
# project_dir (and its subdirectories) are created directly inside each
# test_that() block, not via a shared helper function -
# withr::local_tempdir() registers its cleanup in its caller's frame by
# default, so calling it from a nested helper function would clean the
# tempdir up as soon as that helper returns, before the test body ever
# uses it (confirmed directly - this exact mistake was already made and
# fixed once in this same file).

test_that("ask_user policy logs a clear warning and leaves directories in place when nobody answers", {
  testthat::local_mocked_bindings(read_yes_no = function(prompt) NA)
  project_dir = withr::local_tempdir()
  for (d in c("snakemake_logs", "Mpileup", "Bam", "GATK_Bam"))
    dir.create(file.path(project_dir, d))
  config = list(parameters = list(delete_temp_dirs_policy = "ask_user"))

  log = local_log_capture()
  step_delete_temp_dirs(config, project_dir = project_dir)

  expect_true(dir.exists(file.path(project_dir, "Bam")))
  expect_true(any(grepl("nothing answered", log())))
  expect_true(any(grepl("auto_confirm", log())))
})

test_that("ask_user policy proceeds when a real 'yes' answer comes through", {
  testthat::local_mocked_bindings(read_yes_no = function(prompt) TRUE)
  project_dir = withr::local_tempdir()
  for (d in c("snakemake_logs", "Mpileup", "Bam", "GATK_Bam"))
    dir.create(file.path(project_dir, d))
  config = list(parameters = list(delete_temp_dirs_policy = "ask_user"))

  step_delete_temp_dirs(config, project_dir = project_dir)

  expect_false(dir.exists(file.path(project_dir, "Bam")))
})

test_that("ask_user policy cancels (without the 'nobody answered' warning) when a real 'no' answer comes through", {
  testthat::local_mocked_bindings(read_yes_no = function(prompt) FALSE)
  project_dir = withr::local_tempdir()
  for (d in c("snakemake_logs", "Mpileup", "Bam", "GATK_Bam"))
    dir.create(file.path(project_dir, d))
  config = list(parameters = list(delete_temp_dirs_policy = "ask_user"))

  log = local_log_capture()
  step_delete_temp_dirs(config, project_dir = project_dir)

  expect_true(dir.exists(file.path(project_dir, "Bam")))
  expect_false(any(grepl("nothing answered", log())))
})

test_that("an unset policy behaves the same as explicit ask_user", {
  testthat::local_mocked_bindings(read_yes_no = function(prompt) NA)
  project_dir = withr::local_tempdir()
  for (d in c("snakemake_logs", "Mpileup", "Bam", "GATK_Bam"))
    dir.create(file.path(project_dir, d))
  config = list(parameters = list(delete_temp_dirs_policy = NULL))

  log = local_log_capture()
  step_delete_temp_dirs(config, project_dir = project_dir)

  expect_true(dir.exists(file.path(project_dir, "Bam")))
  expect_true(any(grepl("nothing answered", log())))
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

test_that("skip leaves the directories in place without logging the 'nobody answered' warning", {
  project_dir = withr::local_tempdir()
  for (d in c("snakemake_logs", "Mpileup", "Bam", "GATK_Bam"))
    dir.create(file.path(project_dir, d))
  config = list(parameters = list(delete_temp_dirs_policy = "skip"))

  log = local_log_capture()
  step_delete_temp_dirs(config, project_dir = project_dir)

  expect_true(dir.exists(file.path(project_dir, "Bam")))
  expect_false(any(grepl("nothing answered", log())))
})

test_that("an unrecognized policy value warns once and falls back to ask_user's behavior", {
  testthat::local_mocked_bindings(read_yes_no = function(prompt) NA)
  project_dir = withr::local_tempdir()
  for (d in c("snakemake_logs", "Mpileup", "Bam", "GATK_Bam"))
    dir.create(file.path(project_dir, d))
  config = list(parameters = list(delete_temp_dirs_policy = "not_a_real_policy"))

  log = local_log_capture()
  step_delete_temp_dirs(config, project_dir = project_dir)

  expect_true(dir.exists(file.path(project_dir, "Bam")))
  expect_true(any(grepl("Unknown delete_temp_dirs_policy", log())))
  expect_true(any(grepl("nothing answered", log())))
})
