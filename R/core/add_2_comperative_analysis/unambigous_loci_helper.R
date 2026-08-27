
# Integrating insertions, for the sake of identifying non-ambiguous loci
# Identical to reference. This functions adds another alternative allele, 
# in addition to A, C, G, T, N and GAP, which is INS. This allows finding if
# the insertion should be taken into account as the genotype at this point, 
# or ignored as an artifact. This way all position in the positiontable have 
# exactly the one row.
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

  # Get a position table, and return all sites with unambiguous homozygous call, 
# with no variants other than SNPs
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
  maxcol = max.col(fwd[tocheck, ] + rev[tocheck, ]) # Which allele has highest cover
  allele = colnames(fwd)[maxcol]
  good_snp = allele %in% c("As", "Cs", "Gs", "Ts")

  # Mininmum coverage of forward allele
  good_snp = good_snp & fwd[cbind(tocheck, maxcol)] >= mincovf

  # Mininmum coverage of reverse allele
  good_snp = good_snp & rev[cbind(tocheck, maxcol)] >= mincovr
  
  freq = (fwd + rev)[cbind(tocheck, maxcol)] / rowSums((fwd+rev)[tocheck, ])
  good_snp = good_snp & freq >= minfreq
  
  unambigous[tocheck] = unambigous[tocheck] & good_snp
  return(unambigous)
}

# Representing long stretches of positions (like in long uncovered regions) as 
# a short string of the form firstpos:lastpos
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

# Get the position table and the uncovered position table. Return a list containing:
# 1. ambigous_pos - positions which have an ambigous call or a non-SNP varaint.
# 2. unc_pos - uncovered positions.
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
