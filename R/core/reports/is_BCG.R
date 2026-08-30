#' Distinguish the BCG vaccine strain from wild-type M. bovis by primer coverage
#'
#' BCG (the *M. bovis* vaccine strain) carries deletions relative to
#' wild-type *M. bovis* at specific loci (`ET1`, `ET2`, `ET3` primer
#' regions). This reads the sample's position table around those loci and
#' compares mean base-quality-weighted coverage: a low-covered `ET2` region
#' together with `ET1`+`ET3` coverage well above `ET2`'s is the BCG
#' signature (an RD1-type deletion pattern), versus roughly even coverage
#' across all three for wild-type *M. bovis*.
#'
#' The position table is large, so it's read starting partway through (at
#' `is_BCG_params$skipline`) for efficiency; if that guess overshoots the
#' region of interest (position 1 isn't yet reached), the function
#' backtracks by `is_BCG_params$step` and re-reads, repeating until it
#' covers position 1 or gives up with an error.
#'
#' @param id Sample ID.
#' @param postabfiles Position-table files for all samples; exactly one
#'   matching `id` is required.
#' @param is_BCG_params A list with `skipline`, `step` (position-table
#'   reading parameters), `bcgprimerstart`/`bcgprimerend` (named vectors of
#'   ET1/ET2/ET3 region bounds), `max_ET2` (coverage threshold for ET2), and
#'   `ET1plusET3_over_ET2` (ratio threshold).
#' @return `TRUE` if the sample's coverage pattern matches BCG, `FALSE`
#'   otherwise.
#' @noRd
is_BCG = function(id,
                  postabfiles,
                  is_BCG_params) {
  ptfile = sort_files_by_id(ID = id, filelist = postabfiles, mustall = TRUE) 
  if (length(ptfile) < 1) stop(paste("Cannot find position table file for",id))
  if (length(ptfile) > 1) stop(paste("More than one position table file for",id))

  ptcolnames = c("Pos", "Insindex", "RefBase", "As", 
                 "Cs", "Gs", "Ts", "Ns", "GAPs", "as", 
                 "cs", "gs", "ts", "ns", "gaps", 
                 "Aqual_20", "Cqual_20", "G_qual_20", 
                 "Tqual_20", "Nqual_20", "GAPqual_20")
  skipline = is_BCG_params$skipline
  x = io_read_table(filename = ptfile, 
                    skip = skipline, 
                    header = F,
                    col.names = ptcolnames)
  while (x$Pos[1] > skipline+1) {
    skipline = skipline - is_BCG_params$step
    x = io_read_table(filename = ptfile, 
                      skip = skipline, 
                      header = F,
                      col.names = ptcolnames)
    if (skipline <=1) 
      stop(paste("position table for", id, 
                 "has no info for chomosome positions 1 -", 
                 is_BCG_params$skipline))
  }
  
  # bcgprimerstart = c(ET1=4350168, ET2=4359672, ET3=4359796)
  # bcgprimerend = c(ET1=4350189, ET2=4359693, ET3=4359817)
  
  bcgprimerstart = is_BCG_params$bcgprimerstart
  bcgprimerend = is_BCG_params$bcgprimerend
  
  meanprimercover = sapply(seq_len(length(bcgprimerstart)), function(i) {
    a = x[x$Pos >= bcgprimerstart[[i]] & x$Pos <= bcgprimerend[[i]], 
          grep("qual", names(x))]
    a = a[grep("GAP", names(a), invert = T)]
    a = rowSums(a)
    return(mean(a))
  })
  return(meanprimercover[2] < is_BCG_params$max_ET2 & 
           meanprimercover[2]*is_BCG_params$ET1plusET3_over_ET2 < 
           sum(meanprimercover[c(1,3)]))
}
