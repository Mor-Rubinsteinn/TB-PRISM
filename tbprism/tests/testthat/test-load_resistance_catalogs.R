# Regression test for a real crash found running the pipeline in a Docker
# container on 2026-09-17: load_resistance_catalogs() crashed with a
# low-level "cannot open file ... resistance_catalog/local_catalog.tab" on
# a fresh master_dir. res_region/whotable/whovcf moved to the bundled
# dependencies/resistance_catalog/ in 487eca8, which meant nothing created
# master_dir's OWN resistance_catalog/ directory any more before
# ensure_local_catalog_files() tried to write the local catalog files into
# it - previously that directory's existence was an implicit side effect
# of reading res_region from it.

test_that("load_resistance_catalogs works on a completely fresh master_dir", {
  master_dir = withr::local_tempdir()
  kraken_dir = withr::local_tempdir()
  file.create(file.path(kraken_dir, "hash.k2d"))
  withr::local_envvar(TB_PRISM_MASTER_DIR = master_dir, TB_PRISM_KRAKEN_DB = kraken_dir)
  config = load_config(pipeline_dir = system.file(package = "tbprism"))
  pipeline_dir = system.file(package = "tbprism")

  # The regression: master_dir has no resistance_catalog/ subdirectory at
  # all yet - nothing has ever bootstrapped it.
  expect_false(dir.exists(file.path(master_dir, "resistance_catalog")))

  catalogs = load_resistance_catalogs(config, pipeline_dir)

  expect_true(dir.exists(file.path(master_dir, "resistance_catalog")))
  expect_true(nrow(catalogs$res_region) > 0)
  expect_true(nrow(catalogs$who_vcatalog) > 0)
  expect_true(file.exists(file.path(master_dir, "resistance_catalog", "local_catalog.tab")))
  expect_true(file.exists(file.path(master_dir, "resistance_catalog", "local.vcf")))
})
