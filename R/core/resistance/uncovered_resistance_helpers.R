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


# Keeping only uncovered regions that probably represent deletion, as indicated 
# by their length 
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

