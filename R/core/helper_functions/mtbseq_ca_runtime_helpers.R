# For speed purposes large potential clusters compared separately, and small 
# ones are compared in a batch. We now merge the small clusters for the sake 
# of analyzing them together. 
groups4fastrun = function(pgroup, draft_table, sample_id_new) {
  
  # formulating a function to compute runtime of MTBseq comparative analysis, 
  # depending on the number of samples
  a1 = draft_table$runtime_intercept
  a2 = draft_table$runtime_nsample
  a3 = draft_table$runtime_nsamples_square
  runtime <- function (x) pmax(0, a1 + x*a2 + a3*x^2)
  
  # Uniting small clusters
  pgroup = unite_small_clusters(pgroup, runtime)
  pgroup = split_big_groups(pgroup = pgroup, runtime = runtime, 
                            sample_id_new = sample_id_new)
  return(pgroup)
}

# Uniting small clusters
unite_small_clusters = function(pgroup, runtime) {
  gsize = sort(table(pgroup$group))
  grun = runtime(gsize)
  i=1;
  while (i < length(gsize)) {
    j = i+1
    while (j <= length(gsize)) {
      x = runtime(sum(gsize[i:j]))
      if (x < sum(grun[i:j])) {
        pgroup$group[pgroup$group %in% names(gsize)[i:j]] <- names(gsize)[1]
        gsize = sort(table(pgroup$group))
        grun = runtime(gsize)
        j = i+1
      } else j = j+1 
    }
    i = i+1
  }
  return(pgroup)
}

# Computing total run time for breaking a given group to a given number of parts,
# and comparing each part seperately. All the new samples must appear in each part.
accumulate_runtime = function(runtime, nparts, n_newsamples, n_oldsamples) {
  if (n_oldsamples <=1) return(runtime(n_newsamples + n_oldsamples))
  nparts = min(nparts, n_oldsamples)
  x = rep(seq_len(nparts), length.out = n_oldsamples)
  n = as.integer(table(x)) + n_newsamples
  return(sum(runtime(n)))
}

# Splitting large clusters
# total run time for breaking the run into smaller pieces
split_big_groups = function(pgroup, runtime, sample_id_new) {
  groupname = unique(pgroup$group)
  for (g in groupname) {
    x = pgroup[pgroup$group %in% g,]
    n_newsamples = sum(x$id %in% sample_id_new$id)
    n_oldsamples = sum(!x$id %in% sample_id_new$id)
    if (n_oldsamples == 0) next
    # How much time, relatively, it will take to compare all the new samples in 
    # the group to all the old samples in the group, for each number sub-groups 
    # possible. 
    a = sapply(seq_len(n_oldsamples), function(x) 
      accumulate_runtime(runtime, x, n_newsamples, n_oldsamples))
    nparts = which.min(a) # The optimal number of parts
    if (nparts > 1) {
      parts = rep(1:nparts, length.out = n_oldsamples)
      # the actual split
      xid = tapply(x$id[!x$id %in% sample_id_new$id], parts, function(id)
        c(id, x$id[x$id %in% sample_id_new$id]))
      # Giving a new group name to each sub group
      maxi = max(as.numeric(gsub("group_", "", pgroup$group)))
      xid = lapply(1:length(xid), function(i) 
        data.frame(id = xid[[i]], group = paste("group", maxi+i, sep = "_")))
      pgroup = pgroup[pgroup$group != g, , drop = F]
      pgroup = do.call("rbind", c(list(pgroup), xid))
    }
  }
  return(pgroup)
}
 