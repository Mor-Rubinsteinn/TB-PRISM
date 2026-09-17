# Regression test for a real bug: get_drug_conf()'s RRDR branch indexed
# drug_conf[i, "RIF_Conf_Grade"], but at that point in the loop the
# matrix's columns are still the bare drug codes ("RIF", not
# "RIF_Conf_Grade") - the "_Conf_Grade" suffix is only added once, after
# the loop finishes. Confirmed directly: a mutation falling in rpoB's RRDR
# crashed with "subscript out of bounds" instead of getting graded.

test_helper_res_region = function() {
  data.frame(
    GeneID = "Rv0667", GeneName = "rpoB",
    From = 759807, To = 763325, Frame = 1, Drug = "RIF",
    Product = "DNA-directed RNA polymerase subunit beta",
    stringsAsFactors = FALSE
  )
}

test_that("get_drug_conf grades a mutation in rpoB's RRDR as RIF-resistant, without erroring", {
  mut_table = data.frame(
    POS = 761120, REF = "A", ALT = "T", effect = "missense_variant",
    stringsAsFactors = FALSE
  )
  drug_conf = get_drug_conf(
    mut_table = mut_table,
    res_region = test_helper_res_region(),
    drugs = c("RIF", "INH"),
    LoF = list(effect = character(), gene = list())
  )
  expect_equal(colnames(drug_conf), c("RIF_Conf_Grade", "INH_Conf_Grade"))
  expect_equal(unname(drug_conf[1, "RIF_Conf_Grade"]), "2) Assoc w R - Interim")
  expect_equal(unname(drug_conf[1, "INH_Conf_Grade"]), "")
})

test_that("get_drug_conf grades a non-RRDR rpoB mutation as uncertain significance", {
  mut_table = data.frame(
    POS = 760000, REF = "A", ALT = "T", effect = "missense_variant",
    stringsAsFactors = FALSE
  )
  drug_conf = get_drug_conf(
    mut_table = mut_table,
    res_region = test_helper_res_region(),
    drugs = c("RIF", "INH"),
    LoF = list(effect = character(), gene = list())
  )
  expect_equal(unname(drug_conf[1, "RIF_Conf_Grade"]), "3) Uncertain significance")
})
