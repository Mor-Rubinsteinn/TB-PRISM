# Regression test for a real crash found running the pipeline in Docker
# against real production data on 2026-09-17: get_feature_ablation()
# crashed with "numbers of columns of arguments do not match" the first
# time an uncovered (possible deletion) region's only associated drug in
# resistance_genomic_regions.tab was "FQ" (a fluoroquinolone grouping
# label, not a real drug code - every fluoroquinolone region uses "FQ" in
# that file by convention, expanded to LFX/MXF in code, not data).
# get_drug_conf() already expanded "FQ" this way; get_feature_ablation()'s
# own loop didn't, so `b[i, "FQ_Conf_Grade"] <- ...` silently created a
# brand-new column on the data.frame (confirmed directly - unlike a
# matrix, which would error immediately), giving it one more column than
# `a`, and breaking rbind(a, b).

test_helper_vcatalog = function() {
  conf_grade_cols = paste(c("RIF", "INH", "EMB", "PZA", "LFX", "MXF", "BDQ",
                            "LZD", "CFZ", "DLM", "AMK", "STM", "ETO", "KAN",
                            "CAP"), "Conf_Grade", sep = "_")
  df = data.frame(
    variant = character(), chromosome = character(), POS = integer(),
    REF = character(), ALT = character(), Gene = character(),
    mutation = character(), effect = character(),
    'CHANGES.vs.ver1' = character(), check.names = FALSE,
    stringsAsFactors = FALSE
  )
  for (col in conf_grade_cols) df[[col]] = character()
  df
}

test_that("get_feature_ablation handles an uncovered region whose only drug is FQ, without erroring", {
  # Two resistance regions: "catalogGene", whose deletion is already an
  # explicit vcatalog entry (so the `a` accumulator below is non-empty -
  # exactly what triggers rbind()'s strict column-count check; a zero-row
  # first argument doesn't validate at all, so a single-region version of
  # this test wouldn't actually reproduce the real crash), and "testGene",
  # an FQ-only region not yet in the catalog.
  res_region = data.frame(
    GeneID = c("Rv1111", "Rv9999"),
    GeneName = c("catalogGene", "testGene"),
    From = c(500, 1000), To = c(600, 1100),
    Frame = c(1, 1), Drug = c("RIF", "FQ"),
    Product = c("catalog gene", "test gene"),
    stringsAsFactors = FALSE
  )
  vcatalog = test_helper_vcatalog()
  vcatalog[1, ] = ""
  vcatalog$variant[1] = "catalogGene_deletion"
  vcatalog$chromosome[1] = "NC_000962.3"
  vcatalog$POS[1] = 550

  uncovered = data.frame(
    POS = c(500:559, 1000:1059), Insindex = 0, Ref = "A", Type = "Del",
    Allel = "-", CovFor = 0, CovRev = 0, Qual20 = 0, Freq = 0, Cov = 0,
    Subst = "", Gene = rep(c("catalogGene", "testGene"), each = 60),
    GeneName = rep(c("catalogGene", "testGene"), each = 60),
    Product = "test", ResistanceSNP = "", PhyloSNP = "", InterestingRegion = "",
    stringsAsFactors = FALSE
  )

  result = tryCatch(
    get_feature_ablation(uncovered, res_region, vcatalog),
    error = function(e) { cat("Unexpected error:", conditionMessage(e), "\n"); NULL }
  )

  expect_false(is.null(result))
  expect_equal(sort(result$variant), c("catalogGene_deletion", "testGene_deletion"))
  # The FQ label must expand to both real drug codes, not create a bogus
  # "FQ_Conf_Grade" column.
  expect_false("FQ_Conf_Grade" %in% names(result))
  new_row = result[result$variant == "testGene_deletion", ]
  expect_equal(new_row$LFX_Conf_Grade, "3) Unfamiliar mutation")
  expect_equal(new_row$MXF_Conf_Grade, "3) Unfamiliar mutation")
})
