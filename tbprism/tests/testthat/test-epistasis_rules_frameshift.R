# The WHO catalogue labels frameshift variants "frameshift", where SnpEff says
# "frameshift_variant". The LoF effect list in resistance.yml, which the
# epistasis rules use to recognise a loss-of-function variant in mmpL5 / eis,
# only had the SnpEff term, so a frameshift that came from the catalogue
# never triggered the rules.

config = yaml::read_yaml(file.path(system.file(package = "tbprism"), "dependencies", "resistance.yml"))
LoF = config$LoF_grade2
G1 = "1) Assoc w R"; G2 = "2) Assoc w R - Interim"; G3 = "3) Uncertain significance"

mutations = function(Gene, Effect, conf)
  data.frame(Gene = Gene, Effect = Effect, `Resistance confidence` = conf,
             check.names = FALSE, stringsAsFactors = FALSE)

test_that("resistance.yml's LoF effects cover both frameshift spellings", {
  expect_true(all(c("frameshift", "frameshift_variant") %in% LoF$effect))
})

test_that("BDQ/CFZ: an Rv0678 mutation is overridden by an mmpL5 frameshift, whichever way it is spelled", {
  for (eff in c("frameshift", "frameshift_variant")) {
    dm = mutations(c("Rv0678", "mmpL5"), c("stop_gained", eff), c(G2, G3))
    res = additional_rule_BDQ_CFZ("Mutation with high probability for resistance", dm, "BDQ", LoF)
    expect_match(res, "epistasis", info = eff)
    expect_match(res, "unknown association", info = eff)   # recomputed from the remaining (grade 3) mmpL5 mutation
  }
})

test_that("BDQ/CFZ: a non-LoF mmpL5 variant does not trigger the override", {
  dm = mutations(c("Rv0678", "mmpL5"), c("stop_gained", "missense_variant"), c(G2, G3))
  expect_equal(additional_rule_BDQ_CFZ("summary", dm, "BDQ", LoF), "summary")
})

test_that("AMK/KAN: an eis promoter mutation is overridden by an eis frameshift, whichever way it is spelled", {
  for (eff in c("frameshift", "frameshift_variant")) {
    dm = mutations(c("eis", "eis"), c("upstream_gene_variant", eff), c(G1, G2))
    res = additional_rule_AMK_KAN("Mutation with high probability for resistance", dm, "KAN", LoF)
    expect_match(res, "epistasis", info = eff)
  }
})
