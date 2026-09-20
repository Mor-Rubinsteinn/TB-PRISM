# Regression test for a bug found via real production data (2026-09-20):
# update_local_mutation_catalogs() used to dedup its newv_table by
# `variant` before using it for BOTH the mutation catalog and the variant
# catalog. That's correct for the variant catalog (one row per variant,
# however many mutations cause it) but wrong for the mutation catalog
# (needs one row per distinct mutation, even when several share a
# variant) - it silently dropped every mutation but the first for any
# variant reached more than one way within the same sample.
#
# Confirmed directly: a real sample's 10-base multi-nucleotide
# substitution decomposed into 4 distinct position/ref/alt signatures
# that all annotated to the same codon-level variant
# ("PPE35_p.AlaMet516ThrThr"). 3 of the 4 never made it into the mutation
# catalog, so a later sample whose only match for that variant was one of
# the 3 dropped signatures failed find_mutations_in_mcatalog()'s
# exact-signature lookup with a confusing, sample-unidentifiable error
# ("$ operator is invalid for atomic vectors", from mclapply silently
# turning that failure into a try-error object two functions away).

test_that("split_new_variants_and_mutations keeps every mutation but dedups variants", {
  # Mirrors the real PPE35_p.AlaMet516ThrThr case: 4 distinct signatures,
  # one shared variant.
  newv_table = data.frame(
    variant = c("PPE35_p.AlaMet516ThrThr", "PPE35_p.AlaMet516ThrThr",
               "PPE35_p.AlaMet516ThrThr", "PPE35_p.AlaMet516ThrThr"),
    POS = c(2169059, 2169063, 2169065, 2169068),
    REF = c("C", "A", "CGC", "C"),
    ALT = c("T", "G", "TGT", "A"),
    stringsAsFactors = FALSE
  )

  result = split_new_variants_and_mutations(newv_table)

  expect_equal(nrow(result$mutation_rows), 4)
  expect_setequal(result$mutation_rows$POS, c(2169059, 2169063, 2169065, 2169068))
  expect_equal(nrow(result$variant_rows), 1)
  expect_equal(result$variant_rows$variant, "PPE35_p.AlaMet516ThrThr")
})

test_that("split_new_variants_and_mutations leaves distinct-variant rows untouched", {
  newv_table = data.frame(
    variant = c("rpoB_p.Ser441Leu", "katG_p.Ser315Thr"),
    POS = c(100, 200),
    REF = c("A", "C"),
    ALT = c("G", "T"),
    stringsAsFactors = FALSE
  )

  result = split_new_variants_and_mutations(newv_table)

  expect_equal(nrow(result$mutation_rows), 2)
  expect_equal(nrow(result$variant_rows), 2)
})
