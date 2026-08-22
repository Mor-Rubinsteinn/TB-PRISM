# Helpers for step_build_mst(): resolving a user-chosen sample group,
# estimating full-genome comparison runtime, running the tiered
# draft-level clustering within that group (as an alternative to a full
# pairwise comparison), and exporting a minimum spanning tree to Newick.

# Reads a file listing sample IDs (one per line) and looks up each one's
# library number in the master comparative-analysis sample list, so MTBseq
# can be run on them. Errors clearly (rather than a silent NA/missing
# sample downstream) if a requested sample isn't found there.
resolve_sample_group = function(sample_ids_file, ca_dir, config, step_name) {
  sample_ids = scan(sample_ids_file, what = "", quiet = TRUE)
  sampleidall_file = normalizePath(file.path(ca_dir, config$filenames$all_sample_ids))
  sample_id_all = io_read_table(filename = sampleidall_file, header = FALSE,
                                col.names = c("id", "lib"))

  missing = setdiff(sample_ids, sample_id_all$id)
  if (length(missing) > 0)
    log_abort(step_name = step_name,
              msg = paste("These samples were not found in", sampleidall_file, ":",
                         paste(missing, collapse = ", ")))

  sample_id_all[sample_id_all$id %in% sample_ids, ]
}

# Estimating comparison runtime (in minutes) from draft_table.tsv's fitted
# runtime_intercept/runtime_nsample/runtime_nsamples_square columns for a
# given draft level and sample count. These coefficients were fit from
# observed runtimes of previous comparative-analysis runs on this system;
# treat the result as a rough estimate, not a guarantee.
estimate_runtime_minutes = function(n_samples, draft_row) {
  draft_row$runtime_intercept +
    draft_row$runtime_nsample * n_samples +
    draft_row$runtime_nsamples_square * n_samples^2
}

# Runs the same tiered, progressively-narrowing SNP-distance comparison
# step_find_clusters() uses (screening through increasingly fine draft
# levels, discarding candidates that fail that level's cutoff before
# advancing to the next), but scoped to just this chosen sample group
# instead of comparing new samples against the whole historical database -
# every sample here is "of interest", there's no new-vs-historical
# distinction. Returns the final clusters as a named list of character
# vectors of sample IDs.
#
# This is what "cluster search only, giving up full pairwise comparisons"
# means: samples that don't end up in the same final cluster never get an
# exact pairwise distance from this function, only "known to differ by
# more than that level's cutoff". step_build_mst() computes an exact
# full-genome distance matrix afterward, but only within each resulting
# cluster (which is now small, so that comparison is cheap).
#
# Note: find_draft_level_clusters() also updates each draft level's shared
# Clusters_0SNPs cache (a record of which samples are known to be
# genuinely identical at that level) - that's a deliberate, useful side
# effect shared with the main pipeline's own step_find_clusters(), not
# something specific to this one call.
find_clusters_within_group = function(sample_id, draft_table, mtbseq_steps,
                                      config, project_dir, n_cores) {
  pgroup = data.frame(id = sample_id$id, group = "group_1", stringsAsFactors = FALSE)

  for (i in seq_len(nrow(draft_table))) {
    logger::log_info("\n ### ", draft_table$draft_level[i], " ###\n")

    sample_id = sampleid_in_draftdir(sample_id, draft_table$dir[i],
                                     mtbseq_steps[mtbseq_steps$comperative_analysis == "input", ])
    if (nrow(sample_id) == 0) break
    pgroup = pgroup[pgroup$id %in% sample_id$id, ]

    x = find_draft_level_clusters(pgroup = pgroup,
                                  draft_table = draft_table[i, ],
                                  sample_id = sample_id,
                                  sample_id_new = sample_id,
                                  mtbseq_steps = mtbseq_steps,
                                  groupfile_name = config$filenames$cluster_file,
                                  n_cores = n_cores,
                                  ambigous_file = config$filenames$ambigous_pos,
                                  project_dir = project_dir)

    if (i < nrow(draft_table)) {
      pgroup = add_missing_ids(missing_ids = x$missing, new_ids = sample_id$id,
                               old_pgroup = pgroup, new_pgroup = x$pgroup)
    } else pgroup = x$pgroup

    if (nrow(pgroup) == 0) break
    sample_id = sample_id[sample_id$id %in% pgroup$id, ]
  }

  split(pgroup$id, pgroup$group)
}

# --- Newick export (ported from export_MST_2_newick_topdown.R) ------------
# The algorithm itself (rootnode/collapse_node/write.newick) is unchanged;
# only relocated into the package and given a small wrapper
# (build_mst_newick) that combines building the tree (ape::mst()) with
# writing it out, for step_build_mst()'s use.

# A function for finding the distance from each node to each other node in
# the tree, in case there is no distance matrix.
rootnode = function(MST, nodescore) {
  # starting from leaves that have only a single edge (SEL = single edge leaves)
  sel = names(which(apply(MST, 2, sum) == 1))
  if (all(rownames(MST) %in% sel)) return(names(which.max(nodescore)))
  # Who is the parent of each leaf? (LP = leaf parent)
  lp = apply(MST[, sel] > 0, 2, function(x) names(which(x)))
  # Adding the score of each leaf to its parent (PCCS = Parent Colective Children Score)
  pccs = sapply(unique(lp), function(p) {
    child = names(which(lp == p))
    sum(nodescore[child])
  })
  nodescore[names(pccs)] = nodescore[names(pccs)] + pccs
  x = !(colnames(MST) %in% sel)
  return(rootnode(MST[x, x], nodescore))
}

# A function that gets a minimal spanning tree and a node to be the center
# of the tree, and returns a newick string of the subtree rooted in this
# node.
collapse_node = function(parent, MST, distmat = NULL) {
  parent_children = names(which(MST[, parent] > 0))
  if (length(parent_children) == 0) return(parent)
  children_strings = sapply(parent_children, function(n) {
    MSTn = MST
    MSTn[parent, n] <- MSTn[n, parent] <- 0
    nstring = collapse_node(n, MSTn, distmat)
    if (!is.null(distmat)) nstring = paste(nstring, distmat[parent, n], sep = ":") else
      nstring = paste(nstring, 1, sep = ":")
  })
  parent_string = paste("(", paste(children_strings, collapse = ","), ",", parent, ":0)", sep = "")
  return(parent_string)
}

write.newick = function(MST = NULL, distmat = NULL, filename = NULL) {
  if (!"mst" %in% class(MST)) stop("MST must be of class mst")
  if (is.null(filename)) stop("filename missing")
  # Node names
  nodenames = rownames(MST)
  if (is.null(nodenames) || all(nodenames == "")) {
    if (is.matrix(distmat) || !is.null(colnames(distmat)) || !all(colnames(distmat) == ""))
      nodenames = colnames(distmat) else nodenames = paste("node", 1:length(nodenames))
  }
  while (sum(duplicated(nodenames)) > 0) {
    dupname = unique(nodenames[duplicated(nodenames)])
    for (d in dupname) {
      nodenames[nodenames == d] <- paste(d, 1:sum(nodenames == d), sep = ".")
    }
  }
  if (!is.null(distmat)) {
    if (!is.matrix(distmat) || mode(distmat) != "numeric")
      stop("distmat must be a matrix of numeric values")
    # The central node of the tree: the node with minimum distance from all other nodes
    node0 = names(which.min(apply(distmat, 1, max, na.rm = T)))
  } else {
    # If there is no distance matrix
    node0 = rootnode(MST = MST, nodescore = sapply(colnames(MST), function(x) 1))
  }
  MSTnwk = collapse_node(node0, MST, distmat)
  MSTnwk = paste(MSTnwk, ";", sep = "")
  io_write(MSTnwk, file = filename)
}

# Building a minimum spanning tree from a pairwise distance matrix and
# writing it out as a Newick (.nwk) file, e.g. for loading into GrapeTree
# (https://achtman-lab.github.io/GrapeTree/MSTree_holder.html).
build_mst_newick = function(mat, filename) {
  MST = ape::mst(mat)
  write.newick(MST = MST, distmat = mat, filename = filename)
}
