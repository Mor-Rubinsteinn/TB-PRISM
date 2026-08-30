
#' Read a VCF file via `vcfR`, returning `NULL` for an empty/variant-less file
#'
#' Wraps [vcfR::read.vcfR()] and inspects the fixed-fields matrix
#' ([vcfR::getFIX()]) to detect a VCF with no variant records - `read.vcfR()`
#' can return an object whose fixed fields collapse to a single character
#' vector (rather than a matrix) in that case, so it's coerced to a
#' one-row data frame first to make the row-count check reliable.
#'
#' @param vcffile Path to the VCF file to read.
#' @param verbose Passed through to [vcfR::read.vcfR()]; if `FALSE`
#'   (default), suppresses its progress output.
#' @return A `vcfR` object, or `NULL` if the file contains no variant
#'   records.
#' @noRd
io_read_vcf = function(vcffile, verbose= F) {
  vcf = vcfR::read.vcfR(vcffile, verbose = verbose)
  x = vcfR::getFIX(vcf)
  if (is.character(x))
    x = data.frame(t(x))
  if (length(x) ==0 || nrow(x) == 0)
    return(NULL) else 
    return(vcf)
}
