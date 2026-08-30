#' Match a sample's mutations (from a parsed vcf) to the mutation catalog
#'
#' For each mutation identified in a sample, finds its corresponding entry in
#' `mcatalog` by mutation signature (position/ref/alt) and attaches that
#' entry's catalog `ID`. Mutations whose signature isn't already present in
#' the catalog are first passed through [correct_vcfinfo()] (which applies
#' known artefact corrections and splits multi-allele/multi-codon calls) in
#' an attempt to match them; any mutation that still can't be matched to
#' exactly one catalog entry after that causes an error, since resistance
#' grading downstream depends on every sample mutation having a catalog ID.
#'
#' @param vcfinfo Parsed vcf info data.frame for one sample (e.g. from
#'   `parse_vcfinfo()`), or `NULL`/zero-row.
#' @param mcatalog The mutation catalog: one row per catalog mutation, with
#'   position/ref/alt columns and an `ID` and `INFO` column.
#' @param res_region Resistance-region coordinate table, passed through to
#'   [correct_vcfinfo()] for mutations that need correcting.
#' @param h37rv The H37Rv reference genome, passed through to
#'   [correct_vcfinfo()].
#' @return `vcfinfo` (possibly with some rows corrected/split) with an added
#'   `ID` column giving each row's matching catalog mutation ID. Returns
#'   `character()` if `vcfinfo` is `NULL` or empty.
#' @noRd
find_mutations_in_mcatalog = function(vcfinfo,
                                      mcatalog,
                                      res_region,
                                      h37rv) {
  
  if (is.null(vcfinfo) || nrow(vcfinfo) ==0)
    return(character())

  # Correcting mutations which do not appear in the catalog
  catalog_signature = get_mutation_signature(mcatalog)
  sample_signature = get_mutation_signature(vcfinfo)
  info1 = vcfinfo[sample_signature %in% catalog_signature, ]
  info2 = vcfinfo[!sample_signature %in% catalog_signature, ]
  info2 = correct_vcfinfo(info2, 
                          ignore_signature = catalog_signature, 
                          res_region = res_region, 
                          h37rv)
  vcfinfo = rbind(info1, info2)

  # Chekcing that all variants appear in the databases
  sample_signature = get_mutation_signature(vcfinfo)
  ind = lapply(sample_signature, function(x) which(catalog_signature==x))
  if (sum(sapply(ind ,length)==0) >0) {
    msg = paste(c("The following mutations are not present in the catalog:", 
                  sample_signature[sapply(ind ,length)==0]), collapse = "\n")
    stop(msg)
  }
  if (sum(sapply(ind ,length)>1) >0) {
    msg = paste(c("The following mutations are present more than once in the catalog:", 
                  sample_signature[sapply(ind ,length)>1]), collapse = "\n")
    stop(msg)
  }
  vcfinfo$ID = mcatalog$ID[unlist(ind)]
  return(vcfinfo)
}
  
  