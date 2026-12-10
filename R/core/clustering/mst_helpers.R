# Helpers for step_build_mst(): resolving a user-chosen sample group,
# estimating full-genome comparison runtime, running the tiered
# draft-level clustering within that group (as an alternative to a full
# pairwise comparison), and exporting a minimum spanning tree to Newick.

#' Look up library numbers for a user-chosen list of sample IDs
#'
#' Reads a file listing sample IDs, one per line - each line may be just the
#' ID, or the ID followed by other tab-separated fields (e.g. an ID\\tLib
#' file, like the ones MTBseq's own sampleidfile uses elsewhere in this
#' pipeline), in which case only the first field is used and the rest are
#' ignored. Looks up each ID's library number in the master
#' comparative-analysis sample list, so MTBseq can be run on them. Errors
#' clearly (rather than a silent NA/missing sample downstream) if a
#' requested sample isn't found there.
#'
#' @param sample_ids_file Path to a text file listing sample IDs, one per
#'   line (optionally followed by other tab-separated fields, which are
#'   ignored).
#' @param ca_dir Path to the comparative-analysis directory, containing the
#'   master sample-ID list file.
#' @param config Named list of pipeline configuration (see
#'   [load_config()]).
#' @param step_name Name of the calling step, used in the abort message if
#'   a sample isn't found.
#' @return A data.frame with columns `id` and `lib`, restricted to the
#'   samples listed in `sample_ids_file`.
#' @noRd
resolve_sample_group = function(sample_ids_file, ca_dir, config, step_name) {
  lines = scan(sample_ids_file, what = "", sep = "\n", quiet = TRUE)
  lines = lines[nzchar(lines)]
  sample_ids = vapply(strsplit(lines, split = "\t"), `[[`, character(1), 1)
  sampleidall_file = normalizePath(file.path(ca_dir, config$filenames$all_sample_ids),
                                   mustWork = FALSE)
  sample_id_all = io_read_table_or_null(filename = sampleidall_file, header = FALSE,
                                col.names = c("id", "lib"))
  # Doesn't exist yet if nothing has ever been added to comparative
  # analysis - every requested sample_ids entry is then correctly reported
  # as "not found" by the missing-samples check below.
  if (is.null(sample_id_all))
    sample_id_all = data.frame(id = character(), lib = character())

  missing = setdiff(sample_ids, sample_id_all$id)
  if (length(missing) > 0)
    log_abort(step_name = step_name,
              msg = paste("These samples were not found in", sampleidall_file, ":",
                         paste(missing, collapse = ", ")))

  sample_id_all[sample_id_all$id %in% sample_ids, ]
}

#' Estimate comparative-analysis runtime for a given sample count
#'
#' Estimates comparison runtime (in minutes) from draft_table.tsv's fitted
#' `runtime_intercept`/`runtime_nsample`/`runtime_nsamples_square` columns
#' for a given draft level and sample count. These coefficients were fit
#' from observed runtimes of previous comparative-analysis runs on this
#' system; treat the result as a rough estimate, not a guarantee.
#'
#' @param n_samples Number of samples that would be compared.
#' @param draft_row A one-row data.frame (or list) with the fitted columns
#'   `runtime_intercept`, `runtime_nsample`, and `runtime_nsamples_square`
#'   for a single draft level (see `draft_table.tsv`).
#' @return Estimated runtime, in minutes.
#' @noRd
estimate_runtime_minutes = function(n_samples, draft_row) {
  draft_row$runtime_intercept +
    draft_row$runtime_nsample * n_samples +
    draft_row$runtime_nsamples_square * n_samples^2
}

#' Run tiered draft-level clustering within a user-chosen sample group
#'
#' Runs the same tiered, progressively-narrowing SNP-distance comparison
#' `step_find_clusters()` uses (screening through increasingly fine draft
#' levels, discarding candidates that fail that level's cutoff before
#' advancing to the next), but scoped to just this chosen sample group
#' instead of comparing new samples against the whole historical database -
#' every sample here is "of interest", there's no new-vs-historical
#' distinction.
#'
#' This is what "cluster search only, giving up full pairwise comparisons"
#' means: samples that don't end up in the same final cluster never get an
#' exact pairwise distance from this function, only "known to differ by
#' more than that level's cutoff". [step_build_mst()] computes an exact
#' full-genome distance matrix afterward, but only within each resulting
#' cluster (which is now small, so that comparison is cheap).
#'
#' Note: [find_draft_level_clusters()] also updates each draft level's
#' shared `Isogenic_groups` cache (a record of which samples are known to be
#' genuinely identical at that level) - that's a deliberate, useful side
#' effect shared with the main pipeline's own `step_find_clusters()`, not
#' something specific to this one call.
#'
#' @param sample_id A data.frame with columns `id` and `lib`, the samples
#'   in the chosen group.
#' @param draft_table A data.frame of draft-level definitions, one row per
#'   level in screening order (see `draft_table.tsv`, and
#'   [find_draft_level_clusters()] for the expected columns).
#' @param mtbseq_steps A data.frame listing directories, file names, and
#'   file-name patterns needed for comparative analysis (see
#'   [find_draft_level_clusters()]).
#' @param config Named list of pipeline configuration (see
#'   [load_config()]).
#' @param project_dir The pipeline's working project directory.
#' @param n_cores Number of cores to use for the comparison.
#' @return A named list of character vectors of sample IDs, one element
#'   per final cluster.
#' @noRd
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

#' Pick a central root node for an MST when no distance matrix is available
#'
#' Recursively strips away single-edge leaf nodes (SEL), accumulating each
#' leaf's score onto its parent, until only nodes with more than one edge
#' remain (or all nodes are leaves). This approximates picking the most
#' "central" node of the tree without needing actual pairwise distances,
#' unlike the distance-matrix-based approach used in [write.newick()] when
#' a distance matrix is available.
#'
#' @param MST An adjacency matrix (as produced by `ape::mst()`) of the
#'   minimum spanning tree, subset down at each recursive call to the
#'   remaining non-leaf nodes.
#' @param nodescore A named numeric vector of per-node scores, initially
#'   uniform (see [write.newick()]); accumulated onto parent nodes as
#'   leaves are stripped away.
#' @return The name of the chosen root node.
#' @noRd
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

#' Recursively build a Newick subtree string rooted at a given node
#'
#' Walks the minimum spanning tree outward from `parent`, converting it
#' into a parenthesized Newick subtree string. Each edge already visited
#' (parent-to-child) is zeroed out in a local copy of `MST` before
#' recursing into the child, so the tree isn't walked back on itself.
#' Branch lengths come from `distmat` when supplied, or default to `1`.
#'
#' @param parent Name of the node to root this subtree at.
#' @param MST An adjacency matrix (as produced by `ape::mst()`) of the
#'   minimum spanning tree.
#' @param distmat Optional pairwise distance matrix, used for branch
#'   lengths; if `NULL`, every branch is given length `1`.
#' @return A Newick-format string (without a trailing `;`) for the subtree
#'   rooted at `parent`.
#' @noRd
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

#' Write a minimum spanning tree out as a Newick file
#'
#' Picks a root node (the node with minimum maximum distance to all
#' others, when `distmat` is supplied; otherwise via [rootnode()]),
#' de-duplicates node names if needed (appending `.1`, `.2`, ... suffixes),
#' and writes the resulting tree as a single Newick-format line, terminated
#' with `;`.
#'
#' @param MST An object of class `"mst"` (as produced by `ape::mst()`).
#' @param distmat Optional pairwise distance matrix used both to choose the
#'   root node and to set branch lengths; if `NULL`, all branch lengths are
#'   `1` and the root is chosen via [rootnode()] instead.
#' @param filename Path to write the resulting Newick string to.
#' @return The result of [io_write()]; called primarily for its side effect
#'   of writing `filename`.
#' @noRd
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
  io_write(MSTnwk, filename = filename)
}

#' Build a minimum spanning tree from a distance matrix and write it as Newick
#'
#' Building a minimum spanning tree from a pairwise distance matrix and
#' writing it out as a Newick (`.nwk`) file, e.g. for loading into GrapeTree
#' (<https://achtman-lab.github.io/GrapeTree/MSTree_holder.html>).
#'
#' @param mat A square, symmetric pairwise distance matrix.
#' @param filename Path to write the resulting `.nwk` file to.
#' @return The result of [write.newick()]; called primarily for its side
#'   effect of writing `filename`.
#' @noRd
build_mst_newick = function(mat, filename) {
  MST = ape::mst(mat)
  write.newick(MST = MST, distmat = mat, filename = filename)
}
