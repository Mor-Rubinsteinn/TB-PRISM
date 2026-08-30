#' Write VCF meta-header lines and a fixed-fields table out to a VCF file
#'
#' Writes `vcfmeta` verbatim, followed by the standard 8-column VCF header
#' line (`#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO`) and then
#' `vcffix`'s rows, tab-joined column by column. Writes to a temp file and
#' renames it over `vcffile` so a process killed mid-write never leaves a
#' truncated/corrupted VCF at the target path.
#'
#' @param vcfmeta Character vector of VCF meta-information lines (typically
#'   including the leading `##fileformat=...` line and any `##...` header
#'   lines) to write before the column header.
#' @param vcffix A data frame/matrix of fixed VCF fields (expected to have
#'   columns in `CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO` order,
#'   matching the written header line).
#' @param vcffile Path to write the VCF file to.
#' @return `NULL`, invisibly.
#' @noRd
io_write_vcf = function(vcfmeta, vcffix, vcffile) {
  # Writing to a temp file and renaming over the target so a process killed
  # mid-write never leaves a truncated/corrupted vcf at `vcffile`.
  tmpfile = tempfile(pattern = paste0(".", basename(vcffile), "."),
                     tmpdir = dirname(vcffile))
  write.table(x = data.frame(meta = vcfmeta), file = tmpfile,
              append = F, quote = F, sep = "\t", row.names = F, col.names = F)
  write(x = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        file = tmpfile, append = T)
  vlines = vcffix[, 1]
  for (i in 2:ncol(vcffix))
    vlines = paste(vlines, vcffix[[i]], sep = "\t")
  write(x = vlines, file = tmpfile, ncolumns = 1, append = T, sep = "\n")
  file.rename(tmpfile, vcffile)
  invisible()
}
