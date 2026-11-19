# Found in real data (2026-11-19, PT_resistance, sample 24TBS0214): a complex
# block AGCACGG>CACCT in embC (7 bases -> 5) was cut codon-by-codon at the same
# offsets in REF and ALT, which only makes sense when both have the same
# length. The pieces were AG>CA, ACG>CT and G>"" - the last with an empty ALT.
# That went into the local mutation catalog (local.vcf) as an invalid record
# (empty ALT); vcfR reads it back as garbage, so every later resistance run on
# that catalog aborted with "input string ... is invalid".

bundled = function(...) file.path(system.file(package = "tbprism"), "dependencies", ...)
res_region = io_read_table(bundled("resistance_catalog", "resistance_genomic_regions.tab"))
h37rv = Biostrings::readDNAStringSet(bundled("M._tuberculosis_H37Rv_2015-11-13.fasta"))

block = function(pos, ref, alt)
  data.frame(POS = pos, REF = ref, ALT = alt, stringsAsFactors = FALSE)

# 4240874 lies inside embC, i.e. inside a resistance region, so the old code
# really went on to cut it up (with a REF/ALT of equal length it still does).

test_that("a complex block whose REF and ALT differ in length is kept whole", {
  v = block(4240874, "AGCACGG", "CACCT")
  expect_identical(split_consecutives(v, res_region, h37rv), v)
})

test_that("blocks of unequal length are untouched even next to ordinary rows", {
  v = rbind(block(100, "A", "C"),
            block(4240874, "AGCACGG", "CACCT"),
            block(4240874, "ACGT", "A"),      # deletion with an anchor base
            block(4240874, "A", "ACGT"))      # insertion with an anchor base
  expect_identical(split_consecutives(v, res_region, h37rv), v)
})
