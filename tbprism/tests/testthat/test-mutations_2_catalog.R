# Regression test for a bug found in the 2026-08-27 review:
# which(vcatalog$variant == v)[1] is NA when a variant isn't in the
# catalog, and indexing a data.frame with a NA row index silently
# produces an all-NA row instead of erroring.

test_that("mutations_2_catalog errors clearly, naming the variant, on a catalog mismatch", {
  mut_table = data.frame(ID = "m1", pos = 100, ref = "A", alt = "T", stringsAsFactors = FALSE)
  mcatalog = data.frame(ID = "m1", INFO = "graded_variant=gyrA_TYPO;ID=m1",
                        stringsAsFactors = FALSE)
  vcatalog = data.frame(variant = "rpoB_Ser450Leu", Gene = "rpoB", stringsAsFactors = FALSE)

  expect_error(
    mutations_2_catalog(mut_table, mcatalog, vcatalog, res_region = NULL),
    "gyrA_TYPO"
  )
})

test_that("mutations_2_catalog's catalog-match check doesn't false-positive on a real match", {
  mut_table = data.frame(ID = "m1", pos = 100, ref = "A", alt = "T", stringsAsFactors = FALSE)
  mcatalog = data.frame(ID = "m1", INFO = "graded_variant=rpoB_Ser450Leu;ID=m1",
                        stringsAsFactors = FALSE)
  vcatalog = data.frame(variant = "rpoB_Ser450Leu", Gene = "rpoB", stringsAsFactors = FALSE)

  # res_region = NULL means find_in_region()/get_gene_pos() downstream
  # will still error - this only checks that the error isn't the
  # catalog-mismatch one, i.e. the fixed check correctly let a real match
  # through.
  err = tryCatch({
    mutations_2_catalog(mut_table, mcatalog, vcatalog, res_region = NULL)
    ""
  }, error = function(e) conditionMessage(e))

  expect_false(grepl("not found in the mutation catalog", err))
})
