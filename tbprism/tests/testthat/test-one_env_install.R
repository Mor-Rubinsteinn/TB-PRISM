# The one-environment install (envs/tbprism-tools.yml) has MultiQC and
# Snakemake on PATH instead of in envs named "multiqc"/"snakemake", and
# bioconda's launchers are `trimmomatic` and `snpEff` rather than
# `TrimmomaticPE` and `snpeff`.

fake_tools = function(names, envir = parent.frame()) {
  bin = withr::local_tempdir(.local_envir = envir)
  for (n in names) {
    f = file.path(bin, n)
    writeLines(c("#!/bin/sh", paste("echo", n, "\"$@\"")), f)
    Sys.chmod(f, "0755")
  }
  # Only the fake tools on PATH (the scripts name /bin/sh in full), so a
  # real TrimmomaticPE or conda on this machine can't be found instead.
  withr::local_path(bin, action = "replace", .local_envir = envir)
  bin
}

test_that("conda env prefixes are read from `conda env list --json`", {
  json = c('{', '  "envs": [', '    "/opt/conda",', '    "/opt/conda/envs/bioconda",',
           '    "/home/u/.conda/envs/tbprism-tools"', '  ]', '}')
  expect_equal(conda_env_prefixes(json),
               c("/opt/conda", "/opt/conda/envs/bioconda", "/home/u/.conda/envs/tbprism-tools"))
  expect_equal(conda_env_prefixes("not json"), character(0))
})

test_that("a tool whose named env doesn't exist runs from PATH", {
  fake_tools("multiqc")
  testthat::local_mocked_bindings(conda_env_exists = function(env) FALSE)
  res = io_run_external("multiqc", c("-o", "x"), env = "multiqc", verbose = FALSE)
  expect_equal(res$status, 0)
  expect_equal(res$output, "multiqc -o x")
})

test_that("a tool whose named env exists still runs through conda run", {
  bin = fake_tools("conda")
  withr::local_envvar(TB_PRISM_CONDA_BIN = file.path(bin, "conda"))
  testthat::local_mocked_bindings(conda_env_exists = function(env) TRUE)
  res = io_run_external("multiqc", "-o", env = "multiqc", verbose = FALSE)
  expect_equal(res$output, "conda run -n multiqc multiqc -o")
})

test_that("Trimmomatic: TrimmomaticPE when there is one, else bioconda's trimmomatic PE", {
  fake_tools("trimmomatic")
  expect_equal(trimmomatic_cmd(), "trimmomatic")
  expect_equal(trimmomatic_mode_arg(), "PE")
})

test_that("Trimmomatic: TrimmomaticPE is preferred when both exist", {
  fake_tools(c("TrimmomaticPE", "trimmomatic"))
  expect_equal(trimmomatic_cmd(), "TrimmomaticPE")
  expect_equal(trimmomatic_mode_arg(), character(0))
})

test_that("the Snakefile runs SnpEff under either launcher name", {
  snakefile = readLines(system.file("snakefiles", "Snakefile", package = "tbprism"))
  expect_true(any(grepl("command -v snpeff || command -v snpEff", snakefile, fixed = TRUE)))
})

test_that("envs/tbprism-tools.yml pins every tool and R package", {
  env_file = file.path(system.file(package = "tbprism"), "..", "..", "envs", "tbprism-tools.yml")
  skip_if_not(file.exists(env_file), "not run from a source checkout")
  deps = yaml::read_yaml(env_file)$dependencies
  expect_true(all(grepl("=", deps)))
  pkgs = sub("=.*", "", deps)
  expect_true(all(c("r-base", "kraken2", "fastqc", "trimmomatic", "multiqc", "snakemake",
                    "bwa", "samtools", "bcftools", "freebayes", "htslib", "snpeff") %in% pkgs))
  imports = c("ape", "Biostrings", "data.table", "dplyr", "fs", "logger", "ShortRead",
              "stringr", "svDialogs", "tidyr", "vcfR", "yaml")
  conda_names = ifelse(imports %in% c("Biostrings", "ShortRead"),
                       paste0("bioconductor-", tolower(imports)), paste0("r-", tolower(imports)))
  expect_true(all(conda_names %in% pkgs))
})
