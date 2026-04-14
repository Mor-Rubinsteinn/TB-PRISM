# Using kraken2 results to make sure that the samples we take for MTBseq are 
# Mycobacterium tuberculosis complex. Otherwise, in the comparative analysis part,
# many variants are not covered by the sample which is not MTBC. As a result,
# these variants are filtered out, and the number of variants remaining in the
# anaylsis is so small that all samples appear to be on the same clustser.



evaluate_taxonomy <- function(kraken, cutoffs) {
  # all your genus/species logic here
  # return list(good = logical_vector, details = character_vector)
}