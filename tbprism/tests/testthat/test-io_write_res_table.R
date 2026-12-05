res_mutations = function(...) {
  data.frame(`Genomic Position` = c(...), Ref = "C", `Alternative allele` = "T",
             Gene = "rpoB", Subst = "Ser450Leu", Effect = "missense_variant",
             Freq = 1, Cov = 60, `Resistance confidence` = "1) Assoc w R",
             check.names = FALSE)
}

write_test_table = function(resistance, druglist) {
  f = file.path(withr::local_tempdir(.local_envir = parent.frame()), "S1_resistance_table.tsv")
  suppressWarnings(io_write_res_table(resistance = resistance, tablefile = f,
                                      samplename = "S1", druglist = druglist,
                                      res_catalog = "WHO-TEST"))
  f
}

test_that("the table is flat: one row per mutation, drug and prediction on every row", {
  resistance = list(
    RIF = list(summary = "Mutation conferring resistance",
               mutations = res_mutations(761155, 761156)),
    INH = list(summary = "No Mutation was found", mutations = NULL),
    BDQ = list(summary = "Mutation with unknown association with resistance; comment: Rv0678 mutations cannot confer resistance if genetically linked with LoF variants in mmpL5 (epistasis).",
               mutations = res_mutations(779000)))
  druglist = list(INH = "Isoniazid", RIF = "Rifampicin", BDQ = "Bedaquiline")
  f = write_test_table(resistance, druglist)

  x = read.delim(f, comment.char = "#", check.names = FALSE, colClasses = "character")
  expect_equal(names(x)[1:3], c("Sample", "Drug", "Prediction"))
  expect_true(all(c("Genomic Position", "Gene", "Resistance confidence") %in% names(x)))
  # Drugs in druglist order; a drug with no mutations still has one row.
  expect_equal(x$Drug, c("Isoniazid", "Rifampicin", "Rifampicin", "Bedaquiline"))
  expect_equal(x$`Genomic Position`, c("", "761155", "761156", "779000"))
  expect_equal(x$Prediction[1], "No Mutation was found")
  expect_true(all(x$Sample == "S1"))
  expect_match(x$Prediction[4], "^Mutation with unknown association.*\\(epistasis\\)\\.$")
})

test_that("run information is on '#' lines above the table", {
  f = write_test_table(list(RIF = list(summary = "No Mutation was found", mutations = NULL)),
                       list(RIF = "Rifampicin"))
  lines = readLines(f)
  header = lines[startsWith(lines, "#")]
  expect_true(length(header) >= 3)
  expect_true(all(startsWith(lines[seq_along(header)], "#")))
  expect_true(any(grepl("Resistance table for S1", header)))
  expect_true(any(grepl("Mutation catalog: WHO-TEST", header)))
  expect_equal(lines[length(header) + 1],
               paste(c("Sample", "Drug", "Prediction", res_table_mutation_columns()), collapse = "\t"))
  expect_match(lines[length(header) + 2], "^S1\tRifampicin\tNo Mutation was found\t+$")
})

test_that("every table has the same columns, so tables of several samples stack", {
  none = write_test_table(list(RIF = list(summary = "No Mutation was found", mutations = NULL)),
                          list(RIF = "Rifampicin"))
  some = write_test_table(list(RIF = list(summary = "Mutation conferring resistance",
                                          mutations = res_mutations(761155))),
                          list(RIF = "Rifampicin"))
  read = function(f) read.delim(f, comment.char = "#", check.names = FALSE, colClasses = "character")
  expect_equal(names(read(none)), names(read(some)))
  expect_equal(nrow(rbind(read(none), read(some))), 2)
})

test_that("a tab or newline in a prediction can't break the table", {
  f = write_test_table(list(RIF = list(summary = "line one\nline\ttwo", mutations = NULL)),
                       list(RIF = "Rifampicin"))
  x = read.delim(f, comment.char = "#", colClasses = "character")
  expect_equal(nrow(x), 1)
  expect_equal(x$Prediction, "line one line two")
})
