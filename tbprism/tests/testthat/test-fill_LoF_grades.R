# Found in real data (2026-11-19, PT_resistance 24TBS0197): Rv0678 Tyr92*
# (a stop codon) showed up under Bedaquiline as "2) Assoc w R - Interim" but
# not at all under Clofazimine. The WHO catalog row for that variant has BDQ
# graded and CFZ blank, and the loss-of-function rule from resistance.yml
# (Rv0678 LoF -> grade 2 for BDQ *and* CFZ) is only applied to variants new
# to the catalog, never to catalog variants with a blank drug column.

LoF = list(effect = c("stop_gained", "start_lost", "frameshift_variant", "frameshift"),
           gene = list(Rv0678 = c("BDQ", "CFZ"), katG = "INH"))
G2 = "2) Assoc w R - Interim"

cat_row = function(Gene, effect, ...) {
  grades = list(BDQ_Conf_Grade = "", CFZ_Conf_Grade = "", INH_Conf_Grade = "")
  grades[names(list(...))] = list(...)
  data.frame(variant = paste0(Gene, "_x"), Gene = Gene, effect = effect, grades,
             stringsAsFactors = FALSE)
}

test_that("a LoF variant graded for BDQ but blank for CFZ gets CFZ grade 2", {
  v = cat_row("Rv0678", "stop_gained", BDQ_Conf_Grade = G2)
  res = fill_LoF_grades(v, LoF)
  expect_equal(res$BDQ_Conf_Grade, G2)
  expect_equal(res$CFZ_Conf_Grade, G2)
})

test_that("both the catalog's 'frameshift' and SnpEff's 'frameshift_variant' count as LoF", {
  v = rbind(cat_row("Rv0678", "frameshift", BDQ_Conf_Grade = G2),
            cat_row("Rv0678", "frameshift_variant"))
  res = fill_LoF_grades(v, LoF)
  expect_equal(res$CFZ_Conf_Grade, c(G2, G2))
})

test_that("grades the catalog did give are never changed, including a deliberate 'not associated'", {
  v = rbind(cat_row("Rv0678", "stop_gained", BDQ_Conf_Grade = "1) Assoc w R",
                    CFZ_Conf_Grade = "4) Not assoc w R - Interim"),
            cat_row("Rv0678", "stop_gained", BDQ_Conf_Grade = G2, CFZ_Conf_Grade = "3) Uncertain significance"))
  res = fill_LoF_grades(v, LoF)
  expect_equal(res$BDQ_Conf_Grade, c("1) Assoc w R", G2))
  expect_equal(res$CFZ_Conf_Grade, c("4) Not assoc w R - Interim", "3) Uncertain significance"))
})

test_that("only LoF effects in LoF genes are touched; other drugs and genes stay blank", {
  v = rbind(cat_row("Rv0678", "missense_variant"),          # not LoF
            cat_row("Rv9999", "stop_gained"),               # not a LoF gene
            cat_row("katG", "stop_gained"))                 # LoF gene, drug INH only
  res = fill_LoF_grades(v, LoF)
  expect_equal(res$CFZ_Conf_Grade, c("", "", ""))
  expect_equal(res$BDQ_Conf_Grade, c("", "", ""))
  expect_equal(res$INH_Conf_Grade, c("", "", G2))
})

test_that("missing (NA) grades are filled too, and an empty catalog is fine", {
  v = cat_row("Rv0678", "start_lost")
  v$CFZ_Conf_Grade = NA_character_
  expect_equal(fill_LoF_grades(v, LoF)$CFZ_Conf_Grade, G2)
  expect_equal(nrow(fill_LoF_grades(v[0, ], LoF)), 0)
})

test_that("with the bundled WHO catalog, Rv0678 Tyr92* is grade 2 for both BDQ and CFZ and nothing graded changes", {
  config = yaml::read_yaml(file.path(system.file(package = "tbprism"), "dependencies", "resistance.yml"))
  who = io_read_table(file.path(system.file(package = "tbprism"), "dependencies",
                                "resistance_catalog", "WHO_catalogue_2nd_edition.tab"))
  who = mut_table_uniform_names(who)

  res = fill_LoF_grades(who, config$LoF_grade2)

  row = res$variant == "Rv0678_p.Tyr92*"
  expect_equal(res$BDQ_Conf_Grade[row], G2)
  expect_equal(res$CFZ_Conf_Grade[row], G2)
  graded = who$CFZ_Conf_Grade != "" & !is.na(who$CFZ_Conf_Grade)
  expect_equal(res$CFZ_Conf_Grade[graded], who$CFZ_Conf_Grade[graded])
})
