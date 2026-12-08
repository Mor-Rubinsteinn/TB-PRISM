#' Compute clusters containing the new samples, for a single draft level
#'
#' The core of the tiered clustering process. For the given draft level:
#' deduplicates candidate groups down to one representative per known
#' 0-SNP-identical cluster, splits/merges groups for a manageable run size
#' (see [groups4fastrun()]), runs the actual pairwise comparison (see
#' [pgroup_2_matrices()]), derives both the 0-SNP-identical sub-clusters
#' (further refined by matching ambiguous/uncovered loci - see
#' [filter_by_good_loci()]) and the coarser `maxdist`-cutoff clusters, and
#' persists the 0-SNP cluster cache back to disk for reuse by future runs.
#'
#' @param pgroup A data.frame of potential clusters with two columns: `id`
#'   (sample IDs) and `group` (the potential cluster this sample belongs
#'   to).
#' @param draft_table A one-row data.frame of information about the
#'   current draft level, with columns:
#'   * `draft_level` - level name.
#'   * `n_sites` - number of sites in the draft genome at this level.
#'   * `dir` - directory in which this level "lives".
#'   * `reference_name` - name of the reference genome.
#'   * `window` - if more than one variant occurs within this window in the
#'     same sample, the positions will be excluded.
#'   * `maxdist` - SNP distance used to classify samples into groups via
#'     agglomerative clustering.
#'   * `runtime_intercept`, `runtime_nsample`,
#'     `runtime_nsamples_square` - coefficients fitted to observed runtimes,
#'     used for estimating relative comparison runtime as a function of
#'     sample count (see [groups4fastrun()]).
#' @param sample_id A data.frame with columns `id` (sample IDs) and `lib`
#'   (library number, e.g. `S12`).
#' @param sample_id_new A data.frame (same columns as `sample_id`)
#'   containing only the newly-added sample IDs.
#' @param mtbseq_steps A data.frame listing directories, file names, and
#'   file-name patterns needed for the run or created by it, with columns
#'   `dir`, `file_type`, `file_pattern`, and `comperative_analysis` (whether
#'   this is an input, an output that may be deleted in future runs, or a
#'   final output).
#' @param groupfile_name File name of the persisted 0-SNP cluster cache
#'   (`Isogenic_groups/<groupfile_name>` under `draft_table$dir`).
#' @param n_cores Number of cores to use for the comparison.
#' @param ambigous_file File name of this draft level's ambiguous/uncovered
#'   positions table (under `draft_table$dir`).
#' @param project_dir The pipeline's working project directory.
#' @return A list with two elements: `pgroup`, a data.frame of columns `id`
#'   and `group` giving the clusters found at this draft level (using the
#'   `maxdist` cutoff, but built from the same-representative 0-SNP
#'   clusters), and `missing`, a character vector of sample IDs from
#'   `pgroup` that ended up with no resulting distance matrix (e.g. because
#'   they lacked required files at this draft level).
#' @noRd
find_draft_level_clusters = function(pgroup,
                                     draft_table,
                                     sample_id,
                                     sample_id_new,
                                     mtbseq_steps, 
                                     groupfile_name,
                                     n_cores = 1, 
                                     ambigous_file,
                                     project_dir) {
  
  # 1. loading clusters with zero SNPs within them from previous runs. It's enough to 
  # compare the new samples to only one representative from those clusters.
  
  # logger::log_info(paste("Leaving only one representative from each group", 
  #                        "of samples, which were found to be identical in", 
  #                        "the current draft level in previous runs."))
  
  clusterdir0 = file.path(draft_table$dir, "Isogenic_groups")
  io_create_dirs(clusterdir0)
  prev_group0_file = file.path(clusterdir0, 
                               groupfile_name)
  
  x = io_list_input_files(prev_group0_file, 
                          patterns = basename(prev_group0_file), 
                          step_name = "Find clusters")
  if (length(x) >0) {
    prev_group0 = io_read_table(prev_group0_file)
  } else
    prev_group0 = pgroup[0, ]
  
  prev_group0 = prev_group0[!prev_group0$id %in% sample_id_new$id,]
  # Keeping just one representative:
  pgroup0 = remove_redundancy(pgroup, group = prev_group0)
  sample_id = sample_id[sample_id$id %in% pgroup0$id, ]
  
  # 2. For speed purposes large potential clusters are broken into sub-gruops, 
  # and small ones are compared in a batch.
  pgroup0 = groups4fastrun(pgroup = pgroup0, draft_table = draft_table, 
                           sample_id_new = sample_id_new)
  
  # 3. The actual comparison: for each potential cluster, getting a distance matrix
  # between each pair of samples
  matlist = pgroup_2_matrices(pgroup = pgroup0, 
                              sample_id=sample_id, 
                              draftdir = draft_table$dir, 
                              ref = draft_table$reference_name, 
                              window = draft_table$window, 
                              maxdist = draft_table$maxdist,
                              output_steps = mtbseq_steps[mtbseq_steps$comperative_analysis == "output",], 
                              n_cores = n_cores, 
                              project_dir)
  
  # 4. Getting from each matrix, getting the clusters of identical samples
  newgroups0 = lapply(matlist, matrix2cluster, cutoff = 0)
  
  # 5. Further dividing clusters of identical samples, such that in each sub-
  # cluster all samples have exactly the same ambigous positions and exactly the same
  # uncovered positions
  badposfile = file.path(draft_table$dir, ambigous_file)
  if (file.exists(badposfile)) {
    badpos = io_read_big_table(filename = badposfile, 
                               n_cores = n_cores,
                               colClasses = "character")
    badpos = badpos[paste(badpos$id, badpos$lib) %in% paste(sample_id$id, sample_id$lib), ]
    newgroups0 = groups_by_good_loci(newgroups0, badpos = badpos)
  } else newgroups0 = data.frame(id=character(), group=character(), stringsAsFactors=FALSE)
  
  # 5. Merging all clusters of 0 distances, including clusters from previous runs
  group0 = merge_groups(list(prev_group0, newgroups0))

  # 6. Recording clusters of 0 distances:
  io_update_table(df = group0,
                    filename = prev_group0_file)
 
  # 7. Finding clusters with more than 0 SNPs
  newgroups = lapply(matlist, matrix2cluster, cutoff = draft_table$maxdist)
  pgroup = merge_groups(c(list(group0), newgroups))
  missing = setdiff(pgroup0$id, unlist(sapply(matlist, function(x) rownames(x))))
  return(list(pgroup = pgroup, missing = missing))
}
