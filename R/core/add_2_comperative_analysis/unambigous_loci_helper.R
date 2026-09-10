
#' Fold insertion rows into their base position, as an extra INS allele
#'
#' In MTBseq's position table, an insertion is represented as a separate
#' row (`Insindex == 1`) immediately following its base position
#' (`Insindex == 0`). To let [unambigous_loci()] treat every position as
#' having exactly one row with a fixed set of candidate alleles, this adds
#' `INS`/`ins`/`INSqual_20` columns (forward, reverse, and Q20-quality
#' coverage of the insertion, analogous to the existing `As`/`as`/
#' `Aqual_20` columns) to each base-position row, summed from its following
#' insertion row, then drops the now-redundant insertion rows.
#'
#' @param pt A position-table data.frame, with columns including
#'   `Insindex`, `As`/`Cs`/`Gs`/`Ts`/`Ns`/`GAPs` (forward coverage),
#'   `as`/`cs`/`gs`/`ts`/`ns`/`gaps` (reverse coverage), and
#'   `Aqual_20`/`Cqual_20`/`G_qual_20`/`Tqual_20`/`Nqual_20`/`GAPqual_20`
#'   (Q20 coverage).
#' @return `pt` with the new `INS`/`ins`/`INSqual_20` columns added and
#'   insertion rows (`Insindex == 1`) removed, so each genomic position has
#'   exactly one row.
#' @noRd
add_ins = function(pt) {
  # numeric(nrow(pt)), not a bare 0: assigning a length-1 value to a new
  # column of a 0-row data.frame errors ("replacement has 1 row, data has
  # 0"); numeric(nrow(pt)) is length-0 (all-zero) there and length-nrow(pt)
  # (all-zero) otherwise, matching the original intent either way.
  pt$INS = numeric(nrow(pt))
  pt$ins = numeric(nrow(pt))
  pt$INSqual_20 = numeric(nrow(pt))

  # A genuinely poor-quality sample can have every position filtered out
  # upstream (sample_bad_loci() removes all-uncovered ones), leaving a
  # 0-row pt here. 1:(nrow(pt)-1) below would become 1:-1 = c(1, 0, -1),
  # mixing a positive and negative subscript, which errors - nothing to
  # integrate insertions into in that case anyway.
  if (nrow(pt) == 0) return(pt[pt$Insindex == 0, ])

  ind = which(pt$Insindex[1:(nrow(pt)-1)] == 0 & pt$Insindex[-1] == 1)

  fwd  = pt[, c("As", "Cs", "Gs", "Ts", "Ns", "GAPs")]   #  forward
  rev  = pt[, c("as", "cs", "gs", "ts", "ns", "gaps")] # reverse
  qual20 = pt[, c("Aqual_20", "Cqual_20", "G_qual_20", "Tqual_20", "Nqual_20", "GAPqual_20")]
  
  pt$INS[ind] = rowSums(fwd[ind+1, ])
  pt$ins[ind] = rowSums(rev[ind+1, ])
  pt$INSqual_20[ind] = rowSums(qual20[ind+1, ])
  
  return(pt[pt$Insindex== 0, ])
}

#' Flag positions with an unambiguous, sufficiently-covered homozygous SNP call
#'
#' A position is "good" (unambiguous) if it has sufficient forward,
#' reverse, and Q20 coverage overall, and: either it has only a single
#' candidate allele (already sufficient by definition), or its most
#' abundant allele is one of the four bases (not an insertion/gap/N) and
#' individually meets the forward/reverse coverage and frequency
#' thresholds. Positions below the overall coverage threshold are never
#' checked further and are marked bad outright, to avoid the more
#' expensive per-allele checks on rows that would fail anyway.
#'
#' @param pt A position-table data.frame, expected to already have gone
#'   through [add_ins()] so `INS`/`ins`/`INSqual_20` columns exist.
#' @param mincovf Minimum required forward-strand coverage.
#' @param mincovr Minimum required reverse-strand coverage.
#' @param minphred Minimum required total Q20 coverage.
#' @param minfreq Minimum required frequency of the most abundant allele
#'   (among forward + reverse reads).
#' @return A logical vector, one element per row of `pt`, `TRUE` where the
#'   position is an unambiguous homozygous SNP call (or reference) and
#'   `FALSE` otherwise.
#' @noRd
unambigous_loci = function(pt,
        mincovf =4, mincovr = 4, minphred = 4, minfreq=0.75) {
  
  fwd  = as.matrix(pt[,c("As", "Cs", "Gs", "Ts", "Ns", "GAPs", "INS")])   #  forward
  rev  = as.matrix(pt[,c("as", "cs", "gs", "ts", "ns", "gaps", "ins")]) # reverse
  qual20 = as.matrix(pt[,c("Aqual_20", "Cqual_20", "G_qual_20", "Tqual_20", 
                "Nqual_20", "GAPqual_20", "INSqual_20")])
  
  # Filtering loci with not enough cover in forward, reverse or 20 Phred-score, 
  # regardless of the number of alleles. This saves iterating over rows
  good_cov = (rowSums(fwd) >= mincovf &
           rowSums(rev) >= mincovr) &
            rowSums(qual20) >= minphred
  unambigous = good_cov
  
  # Loci with a single allele that were already past the test for coveage depth in 
  # the previous step are good. No need to check them any farther.
  single_allele = (rowSums(fwd >0) == 1 |
                     rowSums(rev >0) == 1) |
                      rowSums(qual20 >0) == 1
  
  
  tocheck = which(good_cov & !single_allele) # We only need to check positions with more than 
  # one allele and sufficient total coverage depth. This saves a lot of time 
  # iterating over all rows.
  
  # Checking that the most abundant allele is A,C, G or T
  # drop = FALSE: fwd[tocheck, ]/rev[tocheck, ] silently drop to a plain
  # vector (losing row/column structure) whenever tocheck has exactly one
  # element - a completely ordinary case (one well-covered, multi-allele
  # position in an otherwise clean sample) - which then breaks max.col()
  # (needs a matrix) and rowSums() below (errors outright on a vector).
  maxcol = max.col(fwd[tocheck, , drop = FALSE] + rev[tocheck, , drop = FALSE]) # Which allele has highest cover
  allele = colnames(fwd)[maxcol]
  good_snp = allele %in% c("As", "Cs", "Gs", "Ts")

  # Mininmum coverage of forward allele
  good_snp = good_snp & fwd[cbind(tocheck, maxcol)] >= mincovf

  # Mininmum coverage of reverse allele
  good_snp = good_snp & rev[cbind(tocheck, maxcol)] >= mincovr

  freq = (fwd + rev)[cbind(tocheck, maxcol)] / rowSums((fwd+rev)[tocheck, , drop = FALSE])
  good_snp = good_snp & freq >= minfreq
  
  unambigous[tocheck] = unambigous[tocheck] & good_snp
  return(unambigous)
}

#' Compress consecutive positions into compact "first:last" range strings
#'
#' Represents long stretches of consecutive positions (like a long
#' uncovered region) as a short string of the form `"firstpos:lastpos"`,
#' rather than listing every individual position - useful for keeping the
#' ambiguous/uncovered-positions tables compact.
#'
#' @param pos Numeric vector of genomic positions (need not be sorted or
#'   unique-run-aware; sorted internally).
#' @return A named character vector, one element per contiguous run: single
#'   positions are left as-is, and runs of 2+ consecutive positions become
#'   `"first:last"`. Names are the run's first position (as a string).
#'   Empty (length-0 character vector) if `pos` is `NULL` or empty.
#' @noRd
merge_sequential = function(pos) {
  if (is.null(pos) || length(pos) ==0) return(character())
  
  pos = sort(pos)
  d = diff(pos)
  posd = cumsum(c(0, d-1))
  x = tapply(pos, posd, function(p) {
    if (length(p) == 1) return(p)
    paste(min(p), max(p), sep = ":")
  })
  names(x) = sub(":.*", "", x)
  return(x)
}

#' Find a sample's uncovered and ambiguous/non-SNP genomic positions
#'
#' Removes the already-known uncovered positions from the position table,
#' folds insertion rows into their base position (see [add_ins()]) so each
#' remaining position has exactly one row, then flags the ambiguous ones
#' (see [unambigous_loci()]). If [unambigous_loci()] returns any `NA`
#' (unexpected/unhandled data), this returns `NA` as a whole, signalling
#' the failure to the caller rather than silently treating unknown
#' positions as good or bad.
#'
#' @param pt The sample's full position table (before removing uncovered
#'   positions or folding insertions).
#' @param unc_pos Vector of genomic positions already known to be
#'   uncovered (from the uncovered-position table).
#' @return A list with elements `ambig_pos` (positions with an ambiguous
#'   call or a non-SNP variant, raw/unmerged) and `unc_pos` (the input
#'   `unc_pos`, passed through unchanged); or `NA` if [unambigous_loci()]
#'   could not determine some positions. Raw, unmerged positions are
#'   returned so callers can first intersect with a given draft level's
#'   positions, and only then collapse consecutive positions into
#'   `"first:last"` ranges via [merge_sequential()].
#' @noRd
sample_bad_loci = function(pt, unc_pos) {
  
  pt = pt[!pt$`#Pos` %in% unc_pos,]

  # Making sure each position has exactly one row, by integrating insertions
  # into the rows by adding an 'INS' allele
  pt = add_ins(pt)

  good_loci = unambigous_loci(pt)
  if (any(is.na(good_loci))) return(NA)
  ambigous_pos = pt$`#Pos`[!good_loci]

  # Raw, unmerged positions are returned so that callers can first intersect
  # with the positions of a given draft level, and only then collapse
  # consecutive positions into "first:last" ranges via merge_sequential().
  return(list(ambig_pos = ambigous_pos, unc_pos = unc_pos))
 }

#' Group sample IDs by an exactly-matching bad-loci string
#'
#' Given a named vector mapping each sample ID to a "bad loci" string
#' (typically `"<ambig_pos>|<unc_pos>"`, see [filter_by_good_loci()]),
#' repeatedly peels off the first remaining ID, finds every other remaining
#' ID whose bad-loci string has the same length (a cheap pre-filter) and is
#' then exactly identical, and - if more than one ID matches - records that
#' as one output group. IDs with no exact match to anyone else are silently
#' dropped rather than becoming singleton groups, since a group of one
#' means nothing to further split.
#'
#' @param bad_loci A named character vector: names are sample IDs, values
#'   are each sample's bad-loci string. `NA` values are dropped before
#'   grouping (a sample with unknown bad loci can't be matched to anyone).
#' @return A list of character vectors of sample IDs, one element per group
#'   of 2+ samples sharing an identical bad-loci string.
#' @noRd
split_group_by_bad_loci = function(bad_loci) {
  bad_loci = bad_loci[!is.na(bad_loci)]
  nbad = nchar(bad_loci)
  idsleft = names(bad_loci)
  split_group = list()
  while (length(idsleft) > 1) {
    ind = which(nbad[idsleft] == nbad[idsleft[1]])
    if (length(ind) > 1) {
      if (nbad[idsleft[1]] == 0) {
        split_group = c(split_group, list(idsleft[ind]))
      } else {
        ind = ind[bad_loci[idsleft[ind]] == bad_loci[idsleft[1]]]
        if (length(ind) >1) {
          split_group = c(split_group, list(idsleft[ind]))
        }
      }
    }
    idsleft = idsleft[-ind]
  }
  return(split_group)
}
