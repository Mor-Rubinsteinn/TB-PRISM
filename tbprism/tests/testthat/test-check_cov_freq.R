# Regression test for a bug found via real production data (2026-10-01,
# sample ERR4811105 in a CRyPTIC validation run): check_cov_freq() summed
# FREQ once per *row*, not once per distinct allele. split_consecutives()
# splits one multi-base allele call into several sibling rows (one per
# affected codon) that all still carry that one allele's full, undivided
# frequency - correct on its own, since they're not independent events -
# but when two different ALT alleles at the same multiallelic locus both
# span the same wide region, their sibling pieces can overlap each other
# in position, and summing every row at an overlapping position then
# counted one allele's frequency once per sibling instead of once per
# allele, inflating the sum past 1 even for a perfectly ordinary
# multiallelic call.
#
# Confirmed directly: reverting this fix and re-running the exact real
# sample/position (a 2-allele, 14-base substitution at 776392) reproduces
# the exact original error, "The sum of frequencies of all alelles in
# position 776396,...,776405 is greater than 1".

test_that("check_cov_freq does not double-count one allele's frequency across its own split siblings", {
  # Two sibling rows from the SAME allele (same .allele_group), covering
  # adjacent, non-overlapping positions - as split_consecutives() produces.
  # Each still carries that allele's full 0.9 frequency, which must only be
  # counted once when summing - not once per sibling.
  vcfinfo = data.frame(
    POS = c(100, 103),
    REF = c("AAA", "CCC"),
    ALT = c("GGG", "TTT"),
    COV = c(50, 50),
    FREQ = c(0.9, 0.9),
    .allele_group = c("1_1", "1_1"),
    stringsAsFactors = FALSE
  )
  expect_no_error(check_cov_freq(vcfinfo))
})

test_that("check_cov_freq still catches two genuinely different alleles overlapping a position", {
  # Two DIFFERENT alleles (different .allele_group) at the same position,
  # whose frequencies genuinely sum past 1 - a real inconsistency that
  # must still be caught.
  vcfinfo = data.frame(
    POS = c(100, 100),
    REF = c("A", "A"),
    ALT = c("G", "T"),
    COV = c(50, 50),
    FREQ = c(0.7, 0.6),
    .allele_group = c("1_1", "2_1"),
    stringsAsFactors = FALSE
  )
  expect_error(check_cov_freq(vcfinfo), "greater than 1")
})

test_that("check_cov_freq still catches inconsistent coverage at an overlapping position", {
  vcfinfo = data.frame(
    POS = c(100, 100),
    REF = c("A", "A"),
    ALT = c("G", "T"),
    COV = c(50, 40),
    FREQ = c(0.3, 0.3),
    .allele_group = c("1_1", "2_1"),
    stringsAsFactors = FALSE
  )
  expect_error(check_cov_freq(vcfinfo), "different coverages")
})

test_that("correct_vcfinfo resolves the exact real production case (ERR4811105, position 776392)", {
  # A 2-allele, 14-base substitution - confirmed directly to reproduce the
  # original crash before this fix, and to resolve cleanly after it.
  vcfinfo = data.frame(
    CHROM = "Chromosome",
    POS = 776392,
    ID = ".",
    REF = "CGAAAACCTCGGGA",
    ALT = "TGAACACCTCGGGC,CGAACACGTCCGGT",
    RO = 10,
    AO = "40,30",
    stringsAsFactors = FALSE
  )
  vcfinfo = add_freq_cov(vcfinfo)

  # Gene span is a clean multiple of 3 (776380-776421, 42 bases) so
  # Biostrings::translate() doesn't warn about a trailing partial codon -
  # unrelated to what this test is actually checking.
  res_region = data.frame(
    GeneID = "Rv0001", GeneName = "testgene",
    From = 776380, To = 776421, Frame = 1,
    stringsAsFactors = FALSE
  )
  h37rv_seq = paste0(strrep("A", 776379), strrep("C", 51))
  h37rv = list(Biostrings::DNAString(h37rv_seq))

  expect_no_error(
    result <- correct_vcfinfo(vcfinfo, ignore_signature = character(),
                              res_region = res_region, h37rv = h37rv)
  )
  expect_false(".allele_group" %in% names(result))
})
