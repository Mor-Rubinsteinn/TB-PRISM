#' Re-balance candidate groups for a faster batch of comparative-analysis runs
#'
#' Comparing every candidate cluster in its own MTBseq run is wasteful when
#' clusters are small (there's fixed per-run overhead) and impractical when
#' a cluster is huge (runtime grows roughly quadratically with sample
#' count). Using the runtime model fitted in `draft_table`, this first
#' unites small clusters into a shared batch (see
#' [unite_small_clusters()]) and then splits any clusters that are still
#' too large into smaller sub-groups (see [split_big_groups()]), so the
#' resulting groups run in close to minimal total estimated time.
#'
#' @param pgroup A data.frame with columns `id` and `group`, the candidate
#'   clusters to re-balance.
#' @param draft_table A one-row data.frame (or list) with the fitted
#'   runtime columns `runtime_intercept`, `runtime_nsample`, and
#'   `runtime_nsamples_square` for this draft level.
#' @param sample_id_new A data.frame (or anything with an `id` column) of
#'   the newly-added samples, which must appear in every split-off
#'   sub-group (see [split_big_groups()]).
#' @return A data.frame with columns `id` and `group`, the re-balanced
#'   groups.
#' @noRd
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

#' Merge small groups together when doing so is estimated to be faster
#'
#' Sorts groups by size, then greedily looks for a contiguous run of groups
#' (by size rank) whose combined-into-one-batch estimated runtime is less
#' than the sum of their individual estimated runtimes, and merges the
#' first such run found. Whenever groups are merged, they're all renamed to
#' the name of the currently-smallest group (`names(gsize)[1]`) - so
#' repeated merges keep folding into a single, growing batch rather than
#' spreading across multiple partial merges. This repeats (re-sorting sizes
#' after each merge) until no further beneficial merge is found.
#'
#' @param pgroup A data.frame with columns `id` and `group`.
#' @param runtime A function mapping a sample count to an estimated
#'   runtime, e.g. as built in [groups4fastrun()].
#' @return `pgroup` with some groups merged together.
#' @noRd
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

#' Estimate total runtime for splitting a group's old samples into N parts
#'
#' Computes total estimated run time for breaking a given group into
#' `nparts` sub-groups of (roughly evenly distributed) old samples and
#' comparing each part separately - with every new sample repeated in each
#' part, since every new sample must still be compared against every old
#' sample somewhere. If there's only one (or zero) old samples, splitting
#' isn't meaningful and this simply returns the runtime for comparing
#' everything together.
#'
#' @param runtime A function mapping a sample count to an estimated
#'   runtime.
#' @param nparts Requested number of parts to split the old samples into
#'   (capped at `n_oldsamples`).
#' @param n_newsamples Number of new samples, repeated into every part.
#' @param n_oldsamples Number of old (previously-compared) samples, split
#'   across the parts.
#' @return Total estimated runtime (sum across all parts) for this split.
#' @noRd
accumulate_runtime = function(runtime, nparts, n_newsamples, n_oldsamples) {
  if (n_oldsamples <=1) return(runtime(n_newsamples + n_oldsamples))
  nparts = min(nparts, n_oldsamples)
  x = rep(seq_len(nparts), length.out = n_oldsamples)
  n = as.integer(table(x)) + n_newsamples
  return(sum(runtime(n)))
}

#' Split groups whose comparison is estimated to run faster in pieces
#'
#' For each group with at least one old (previously-compared) sample, tries
#' every possible number of sub-groups (from 1 up to the number of old
#' samples) via [accumulate_runtime()] and picks whichever is estimated
#' fastest. If that optimum is more than one part, the group's old samples
#' are distributed round-robin across that many new sub-groups (each new
#' sub-group also getting every new sample), and given fresh group names
#' numbered above the current maximum group number. Groups with no old
#' samples are left untouched (a group of only-new samples has nothing to
#' split against).
#'
#' @param pgroup A data.frame with columns `id` and `group`.
#' @param runtime A function mapping a sample count to an estimated
#'   runtime.
#' @param sample_id_new A data.frame (or anything with an `id` column) of
#'   the newly-added samples, repeated into every split-off sub-group.
#' @return `pgroup` with any oversized groups split into faster-to-run
#'   sub-groups.
#' @noRd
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
 