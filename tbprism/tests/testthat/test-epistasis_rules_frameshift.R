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

# Found when re-running the CRyPTIC analysis (2026-11-19): the BDQ/CFZ epistasis
# comment contained a line break, so a report with it could not be read back by
# io_read_resistance() (it takes the drug's summary from one line and the
# mutation table's header from the next).

test_that("the epistasis comments are one line, and cut at ';' by the analyses", {
  dm = mutations(c("Rv0678", "mmpL5"), c("stop_gained", "frameshift"), c(G2, G3))
  bdq = additional_rule_BDQ_CFZ("Mutation with high probability for resistance", dm, "BDQ", LoF)
  dm2 = mutations(c("eis", "eis"), c("upstream_gene_variant", "frameshift"), c(G1, G2))
  kan = additional_rule_AMK_KAN("Mutation with high probability for resistance", dm2, "KAN", LoF)
  for (x in c(bdq, kan)) {
    expect_false(grepl("\n", x))
    expect_match(x, "; comment: ")
  }
  expect_equal(sub(";.*", "", bdq), "Mutation with unknown association with resistance")
})

test_that("a report whose BDQ summary carries the epistasis comment can be read back", {
  druglist = list(BDQ = "Bedaquiline", CFZ = "Clofazimine")
  dm = mutations(c("Rv0678", "mmpL5"), c("stop_gained", "frameshift"), c(G2, G3))
  summary = additional_rule_BDQ_CFZ("x", dm, "BDQ", LoF)
  f = withr::local_tempfile(fileext = ".tsv")
  writeLines(c("Resistance report for S1", "",
               "Bedaquiline", summary,
               "Genomic Position\tRef\tAlternative allele\tGene\tSubst\tEffect\tFreq\tCov\tResistance confidence\tGene position\tCodon number\tProduct",
               "100\tA\tT\tRv0678\tTyr92*\tstop_gained\t1\t50\t2) Assoc w R - Interim\t276\t92\tNA",
               "", "Clofazimine", "No Mutation was found", ""), f)
  res = io_read_resistance(f, druglist)
  expect_equal(res$BDQ$summary, summary)
  expect_equal(nrow(res$BDQ$mutations), 1)
  expect_equal(res$CFZ$summary, "No Mutation was found")
})
