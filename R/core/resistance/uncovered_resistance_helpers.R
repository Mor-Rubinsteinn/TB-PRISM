#' Convert an uncovered position range to a position relative to its gene
#'
#' Like [get_gene_pos()] but for an uncovered-region "mutation" whose `POS`
#' is a `"<start> to <end>"` range string rather than a single position; the
#' whole range must fall within a single resistance region, or this errors
#' naming the offending range. Handles strand direction the same way
#' [get_gene_pos()] does (forward from the region's start on the plus
#' strand, backward from its end on the minus strand), including for
#' upstream regions, and returns the result in the same `"<start> to <end>"`
#' range format (reversed order for minus-strand genes, since gene-relative
#' coordinates run opposite to genomic ones there).
#'
#' @param a A data.frame of uncovered "mutations" with a `POS` column
#'   holding `"<start> to <end>"` range strings.
#' @param res_region Resistance-region coordinate table.
#' @return A character vector, one gene-relative `"<start> to <end>"` range
#'   string per row of `a`.
#' @noRd
get_uncovered_gene_pos = function(a,
                                  res_region) {
  sapply(seq_len(nrow(a)), function(i) {
    position = strsplit(a$POS[i], split = " *to *")[[1]]
    position = as.numeric(position)
    j = which(res_region$From <= min(position) & res_region$To >= max(position))[1]
    # which(...)[1] is NA if the uncovered stretch doesn't fall entirely
    # within a single resistance region (e.g. it spans more than one
    # gene's region) - failing loudly here, naming the position range, is
    # far more useful than the opaque "missing value where TRUE/FALSE
    # needed" error res_region$Frame[j] would throw a line down.
    if (is.na(j))
      stop("Uncovered position(s) ", paste(position, collapse = " to "),
          " do not fall entirely within a single resistance region.")
    if (res_region$Frame[j] > 0) {
      if (length(grep("upstream", res_region$GeneName[j])) > 0) {
        position = position - res_region$To[j] - 1
      } else position = position - res_region$From[j] + 1
    } else {
      if (length(grep("upstream", res_region$GeneName[j])) > 0) {
        position = res_region$From[j] - position -1
      } else position = res_region$To[j] - position +1
      position = rev(position)
    }
    return(paste(position, collapse = " to "))
  })
}


#' Merge adjacent uncovered positions into single deletion-range rows
#'
#' Groups consecutive uncovered positions that belong to the same
#' resistance region into one row per contiguous stretch, collapsing `POS`
#' and `gene_pos` into `"<first> to <last>"` range strings and concatenating
#' the individual `Ref` bases. Positions are grouped by resistance region
#' name plus a running "gap count" (`posd`, incremented whenever there's a
#' break in genomic position continuity), so a break in coverage always
#' starts a new group even within the same region.
#'
#' @param u A data.frame of uncovered positions (already restricted to
#'   resistance-relevant, individually-numbered rows), with `POS`,
#'   `ResistanceRegion`, `gene_pos`, `Ref` columns.
#' @return A data.frame with one row per contiguous uncovered stretch;
#'   `u` unchanged if `NULL` or empty.
#' @noRd
merge_uncovered = function(u) {
  if (is.null(u) || nrow(u) ==0) return(u)
  
  u = u[order(u$POS), ]
  d = diff(u$POS)
  posd = cumsum(c(0, d-1))
  # samecol = c("Insindex", "Type", "Allele", "Gene", "GeneName", "Product",
  # "ResistanceRegion")
  # x = apply(u[, samecol], 1, paste, collapse = "_")
  # x = paste(x, posd, sep = "_")
  x = paste(u$ResistanceRegion, posd, sep = "_")
  A = tapply(seq_len(nrow(u)), x, function(i) {
    a = u[i[1], ]
    a$POS = paste(u$POS[c(i[1], max(i))], collapse = " to ")
    a$gene_pos = paste(u$gene_pos[c(i[1], max(i))], collapse = " to ")
    a$Ref = paste(u$Ref[i], collapse = "")
    rownames(a) = NULL
    return(a)
  }, simplify = F)
  names(A) = NULL
  do.call("rbind", A)
}


#' Keep only uncovered stretches long enough to plausibly be real deletions
#'
#' Short gaps in coverage are usually just sequencing noise rather than
#' genuine deletions; this identifies contiguous runs of uncovered
#' positions (by looking for breaks in consecutive `POS` values) and keeps
#' only rows belonging to a run at least `uc_length` positions long.
#'
#' @param u A data.frame of uncovered positions with a `POS` column, or
#'   `NULL`/all-`NA`/empty.
#' @param uc_length Minimum length (in bases) of a contiguous uncovered run
#'   to keep.
#' @return The subset of `u`'s rows belonging to a long-enough run; `NULL`
#'   if none qualify, or `u` unchanged if `NULL`/empty to begin with.
#' @noRd
large_deletions = function(u, uc_length = 0) {
  if ((is.null(u) || all(is.na(u))) || nrow(u) ==0) return(u)
  d = diff(u$POS)
  wh = c(0, which(d >1))
  wh =union(wh, length(d)+1)
  dd = diff(wh) ## dd is the length of the continuous uncovered positions
  x = dd >= uc_length
  if (sum(x) == 0) return(NULL)
  wh1 = wh[-length(wh)][x] +1
  wh2 =wh[-1][x]
  a = lapply(seq_len(sum(x)), function(i) (wh1[i]):(wh2[i]))
  a = sort(unique(unlist(a)))
  return(u[a, ])
}

