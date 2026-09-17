# ensure_local_catalog_files() bootstraps the three "local" catalog files
# (local_catalog.tab, local.vcf, mutations_in_our_samples.tab) the first
# time a master_dir doesn't have them yet - previously these had to be
# created by hand before the very first resistance run, or reading them
# (here or inside update_local_mutation_catalogs()) crashed with a
# confusing, low-level "cannot open the connection" error.

test_helper_config = function() {
  # withr::local_envvar(), not a bare load_config() call: load_config()
  # also resolves master_dir/kraken_db_path (prompting, or aborting
  # non-interactively - see resolve_config_path()), which this test has no
  # need to exercise and would otherwise abort on. Both need to satisfy
  # resolve_config_path()'s own validity check to be accepted as already
  # configured (dir.exists() for master_dir; a hash.k2d file for
  # kraken_db_path).
  master_dir = withr::local_tempdir()
  kraken_dir = withr::local_tempdir()
  file.create(file.path(kraken_dir, "hash.k2d"))
  withr::local_envvar(TB_PRISM_MASTER_DIR = master_dir, TB_PRISM_KRAKEN_DB = kraken_dir)
  load_config(pipeline_dir = system.file(package = "tbprism"))
}

test_that("ensure_local_catalog_files creates all three files with correct headers when missing", {
  catalog_dir = withr::local_tempdir()
  config = test_helper_config()
  pipeline_dir = system.file(package = "tbprism")

  ensure_local_catalog_files(catalog_dir, config, pipeline_dir)

  local_table = file.path(catalog_dir, config$filenames$resmut_catalg$localtable)
  local_vcf = file.path(catalog_dir, config$filenames$resmut_catalg$localvcf)
  sample_mut = file.path(catalog_dir, config$filenames$resmut_catalg$mutations2samples)

  expect_true(file.exists(local_table))
  expect_true(file.exists(local_vcf))
  expect_true(file.exists(sample_mut))

  # local_catalog.tab's header must exactly match the bundled WHO variant
  # table's - they get rbind()'d together elsewhere, so any mismatch here
  # would only surface later as a confusing column-alignment bug.
  who_header = readLines(file.path(pipeline_dir, "dependencies", "resistance_catalog",
                                   config$filenames$resmut_catalg$whotable), n = 1)
  expect_equal(readLines(local_table, n = 1), who_header)

  # local.vcf must be a valid, parseable (if empty) VCF - the real
  # regression this whole fix is about: a NULL/empty vcfR object used to
  # crash the next real read of this file.
  vcf = vcfR::read.vcfR(local_vcf, verbose = FALSE)
  expect_s4_class(vcf, "vcfR")
  expect_equal(nrow(vcfR::getFIX(vcf)), 0)

  expect_equal(readLines(sample_mut, n = 1), "samplename\tmutation_id")
})

test_that("ensure_local_catalog_files leaves existing files untouched", {
  catalog_dir = withr::local_tempdir()
  config = test_helper_config()
  pipeline_dir = system.file(package = "tbprism")

  local_table = file.path(catalog_dir, config$filenames$resmut_catalg$localtable)
  writeLines("existing content", local_table)

  ensure_local_catalog_files(catalog_dir, config, pipeline_dir)

  expect_equal(readLines(local_table), "existing content")
})

test_that("a freshly-bootstrapped local.vcf can be read back by the same code path update_local_mutation_catalogs() uses", {
  # This is the actual regression: vcfR::read.vcfR() + getFIX() on a
  # zero-record (but validly-headered) VCF must produce the same
  # CHROM/POS/ID/REF/ALT/QUAL/FILTER/INFO shape a populated file would,
  # not something get_mutation_signature() chokes on.
  catalog_dir = withr::local_tempdir()
  config = test_helper_config()
  ensure_local_catalog_files(catalog_dir, config, system.file(package = "tbprism"))

  local_vcf_path = file.path(catalog_dir, config$filenames$resmut_catalg$localvcf)
  vcf = vcfR::read.vcfR(local_vcf_path, verbose = FALSE)
  local_mutations = data.frame(vcfR::getFIX(vcf, getINFO = TRUE))

  expect_equal(colnames(local_mutations),
              c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"))
  expect_equal(nrow(local_mutations), 0)
  expect_equal(get_mutation_signature(local_mutations), character())
})
