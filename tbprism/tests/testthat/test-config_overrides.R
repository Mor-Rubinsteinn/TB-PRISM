# Per-run overrides of the dependencies/*.yml settings (config_overrides in
# run_pipeline(), `--set`/`--config` on the command line).

defaults = function() read_config_files(system.file(package = "tbprism"))

test_that("key=value overrides set numbers, text and nested keys, with or without 'parameters.'", {
  config = apply_config_overrides(defaults(), c(
    "cutoffs.min_cover=30",
    "parameters.cutoffs.mtbseq.fastqc.nbase=1e8",
    "mtb_include_policy=takeall",
    "trim_param.MINLEN=36"))

  expect_identical(config$parameters$cutoffs$min_cover, 30L)
  expect_equal(config$parameters$cutoffs$mtbseq$fastqc$nbase, 1e8)
  expect_identical(config$parameters$mtb_include_policy, "takeall")
  expect_identical(config$parameters$trim_param$MINLEN, 36L)
  # untouched neighbours stay as they were
  expect_identical(config$parameters$cutoffs$mtbseq$fastqc$mingc,
                   defaults()$parameters$cutoffs$mtbseq$fastqc$mingc)
})

test_that("text settings stay text: 'yes'/'no' are not turned into TRUE/FALSE", {
  config = apply_config_overrides(defaults(), "report_res_mutations.report_2line=no")
  expect_identical(config$parameters$report_res_mutations$report_2line, "no")
})

test_that("lists, null and numbers in text settings are handled", {
  config = apply_config_overrides(defaults(), c(
    "top_taxa.taxonnames=genus,species",
    "mst_runtime_warning_minutes=null",
    "nc=8",
    "keep_NTM_trimmed=FALSE"))

  expect_identical(config$parameters$top_taxa$taxonnames, c("genus", "species"))
  expect_true("mst_runtime_warning_minutes" %in% names(config$parameters))
  expect_null(config$parameters$mst_runtime_warning_minutes)
  expect_identical(get_n_cores(config$parameters$nc), 8L)
  expect_false(config$parameters$keep_NTM_trimmed == "TRUE")
})

test_that("later overrides win over earlier ones", {
  config = apply_config_overrides(defaults(),
                                  c("cutoffs.min_cover=30", "cutoffs.min_cover=40"))
  expect_identical(config$parameters$cutoffs$min_cover, 40L)
})

test_that("unknown keys, sections, bad policy values and non-numbers are rejected", {
  expect_error(apply_config_overrides(defaults(), "cutoffs.mincover=30"),
               "Unknown config key.*Available keys there: .*min_cover")
  expect_error(apply_config_overrides(defaults(), "cutoffs=30"), "is a section")
  expect_error(apply_config_overrides(defaults(), "mtb_include_policy=always"),
               "Allowed values: skip, takeall, quit, ask_user")
  expect_error(apply_config_overrides(defaults(), "cutoffs.min_cover=high"),
               "expects a number")
  expect_error(apply_config_overrides(defaults(), "not_a_file_or_pair"),
               "neither a key=value pair nor an existing YAML file")
})

test_that("overrides can come from a YAML file, in either layout, and from a nested list", {
  f1 = withr::local_tempfile(fileext = ".yml")
  writeLines(c("parameters:", "  cutoffs:", "    min_cover: 30",
               "resistance:", "  res_catalog: my_catalog"), f1)
  f2 = withr::local_tempfile(fileext = ".yml")
  writeLines(c("cutoffs:", "  min_cover: 50",
               "top_taxa:", "  taxonnames: [genus]"), f2)

  config = apply_config_overrides(defaults(), f1)
  expect_identical(config$parameters$cutoffs$min_cover, 30L)
  expect_identical(config$resistance$res_catalog, "my_catalog")

  config = apply_config_overrides(defaults(), c(f1, f2, "cutoffs.min_cover=60"))
  expect_identical(config$parameters$cutoffs$min_cover, 60L)
  expect_identical(config$parameters$top_taxa$taxonnames, "genus")

  config = apply_config_overrides(defaults(),
                                  list(parameters = list(already_in_ca = "skip")))
  expect_identical(config$parameters$already_in_ca, "skip")

  bad = withr::local_tempfile(fileext = ".yml")
  writeLines(c("cutoffs:", "  mincover: 30"), bad)
  expect_error(apply_config_overrides(defaults(), bad), "Unknown config key")
  writeLines(c("update_policy: skip"), bad)
  expect_error(apply_config_overrides(defaults(), bad), "is a section")
})

test_that("load_config() applies overrides, and an explicit master_dir beats the env var", {
  env_dir = withr::local_tempdir()
  cli_dir = withr::local_tempdir()
  withr::local_envvar(TB_PRISM_MASTER_DIR = env_dir)

  config = load_config(system.file(package = "tbprism"), need_kraken_database = FALSE,
                       overrides = c("cutoffs.min_cover=30"))
  expect_identical(config$parameters$cutoffs$min_cover, 30L)
  expect_identical(config$dirs$master_dir, env_dir)

  config = load_config(system.file(package = "tbprism"), need_kraken_database = FALSE,
                       overrides = paste0("dirs.master_dir=", cli_dir))
  expect_identical(config$dirs$master_dir, cli_dir)

  expect_error(load_config(system.file(package = "tbprism"), need_kraken_database = FALSE,
                           overrides = "dirs.master_dir=/no/such/dir"))
})

test_that("overrides are logged, shared-data ones as warnings, and the run's config is saved", {
  log = local_log_capture()
  project_dir = withr::local_tempdir()
  config = apply_config_overrides(defaults(),
                                  c("cutoffs.min_cover=30", "seqplatform=ask_user"))

  log_config_overrides(config, project_dir = project_dir)

  expect_true(any(grepl("WARN.*cutoffs.min_cover = 30.*master_dir", log())))
  expect_true(any(grepl("INFO.*seqplatform = ask_user", log())))
  saved = list.files(project_dir, pattern = "^TB-PRISM_config_.*\\.yml$", full.names = TRUE)
  expect_length(saved, 1)
  expect_identical(yaml::read_yaml(saved)$parameters$cutoffs$min_cover, 30L)
})

test_that("the command line collects --set and --config in order, and other options", {
  f = withr::local_tempfile(fileext = ".yml")
  writeLines("cutoffs: {min_cover: 30}", f)

  opts = cli_parse_args(c("-p", "/proj", "--steps", "qc,map", "-s", "resistance",
                          "--set", "cutoffs.min_cover=40", "--config", f,
                          "--set=nc=4", "--input-files=a.fq,b.fq"))
  expect_identical(opts$project_dir, "/proj")
  expect_identical(opts$steps, c("qc", "map", "resistance"))
  expect_identical(opts$input_files, c("a.fq", "b.fq"))
  expect_identical(opts$overrides, c("cutoffs.min_cover=40", normalizePath(f), "nc=4"))

  expect_error(cli_parse_args(c("--set", "nokeyvalue")), "KEY=VALUE")
  expect_error(cli_parse_args("--bogus"), "Unknown argument")
  expect_error(cli_parse_args("--project-dir"), "needs a value")
})

test_that("cli_main passes the options through to run_pipeline()", {
  got = NULL
  testthat::local_mocked_bindings(run_pipeline = function(...) got <<- list(...))

  status = cli_main(c("-p", "/proj", "-s", "resistance", "--set", "already_in_ca=skip"))

  expect_identical(status, 0L)
  expect_identical(got$project_dir, "/proj")
  expect_identical(got$steps, "resistance")
  expect_identical(got$config_overrides, "already_in_ca=skip")
  expect_null(got$input_files_list)   # run_pipeline()'s own default applies

  # relative paths are made absolute against where the command was run
  withr::local_dir(withr::local_tempdir())
  cli_main(c("-p", "/proj", "-i", "files.txt", "--sample-ids-file", "ids.txt"))
  expect_identical(got$input_files_list, file.path(fs::path_abs("."), "files.txt"))
  expect_identical(got$sample_ids_file, file.path(fs::path_abs("."), "ids.txt"))

  expect_identical(suppressMessages(cli_main(c("--set", "cutoffs.nope=1", "--show-config"))), 1L)
})
