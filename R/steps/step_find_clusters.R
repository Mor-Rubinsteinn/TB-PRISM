#' Find transmission clusters among sequenced samples
#'
#' Compares the newly sequenced samples against all previously sequenced
#' samples to identify potential transmission clusters. Comparisons are
#' performed in order of increasing resolution: 62 lineage-informative
#' positions, 4,000 SNPs, 30,956 SNPs, and finally the full genome. At each
#' level, candidate clusters that do not survive the SNP-distance cutoff are
#' discarded before advancing to the next level, making the approach
#' computationally efficient. Clusters containing at least one new sample are
#' written to the project directory and to the project-wide cluster file.
#'
#' @param config Named list of pipeline configuration loaded from the YAML
#'   files in `inst/dependencies/` (see [load_config()]).
#' @param draft_table `data.frame` defining the draft levels and their
#'   parameters (directory, SNP positions file, distance cutoff, expected
#'   runtime), as read from `draft_table.tsv`.
#' @param mtbseq_steps `data.frame` describing the ordered MTBseq steps and
#'   their expected output files, as read from `MTBseq_steps.tsv`.
#' @param pipeline_dir Path to the root of the tbprism installation.
#' @param project_dir Path to this sequencing run's project directory.
#'
#' @return Invisibly returns `NULL`.
#' @export
step_find_clusters = function(config,
                              draft_table,
                              mtbseq_steps,
                              pipeline_dir,
                              project_dir
                              ) {
  
  step_name = "Step: Finding clusters"

  empty_group = data.frame(id=character(), group = character(), stringsAsFactors = F)

  # 1. Getting the newly sequenced sample IDs
  sampleidfile = normalizePath(file.path(project_dir,
                                         config$dirs$this_project$mtbseq_dir,
                                         config$filenames$mtbseq_sampleid))
  sample_id_new_all <-  io_read_table(filename = sampleidfile, header = F, 
                                  col.names = c("id", "lib"))
  
  
  # 2. Checking if all new samples were already checked for clusters
  cluster_file = file.path(project_dir,
                           config$dirs$this_project$Clusters,
                           config$filenames$cluster_file) 
  cluster_file = suppressWarnings(normalizePath(cluster_file))
  if (file.exists(cluster_file)) {
    found_groups = io_read_table(cluster_file)
    if (all(sample_id_new_all$id %in% found_groups$id)) {
      logger::log_info("Clusters were already searched for.\n\n")
      return(invisible())
    }
    else {
      sample_id_new = sample_id_new_all[!sample_id_new_all$id %in% found_groups$id,]
    }
  } else {
    found_groups = empty_group
    sample_id_new = sample_id_new_all
  }
  
  # Adding the full path to the table with parameter for different draft levels
  ca_dir = normalizePath(
    file.path(config$dirs$master_dir, 
              config$dirs$all$comperative_analysis$topdir))
  draft_table$dir = normalizePath(
    file.path(ca_dir, 
              draft_table$dir))
  
  ca_mtbseq_dirs =
    mtbseq_steps$dir[nchar(mtbseq_steps$comperative_analysis) >0]
  for (i in seq_len(nrow(draft_table))) {
    io_create_dirs(mother_dir = draft_table$dir[i], subdirs = ca_mtbseq_dirs)
    # Every draft level (including full genome) is compared via MTBseq's
    # own TBjoin step below, which needs its reference genome installed in
    # MTBseq's own var/ref/ first - see io_ensure_mtbseq_ref().
    io_ensure_mtbseq_ref(draft_table$reference_name[i], pipeline_dir = pipeline_dir)
  }
  
  #  Checking if any of the new samples are identical
  project_group_dir = normalizePath(file.path(project_dir,
                                              config$dirs$this_project$mtbseq_dir, 
                                              "Groups"))
  matrixfile = 
    io_list_input_files(project_group_dir, patterns = 
                          mtbseq_steps$file_pattern[mtbseq_steps$file_type == "matrix"] |>
                          stringr::str_replace("<project>", "") |>
                          stringr::str_replace("<nsamples>", "[0-9]+"),
                        step_name = step_name)
                   
  if (length(matrixfile) >0) {
    matlist = lapply(matrixfile, function(distmatfile)
      io_read_distmatrix(distmatfile))
    newgroups0 = lapply(matlist, matrix2cluster, cutoff = 0)
    group0_new = merge_groups(newgroups0)
  } else {
    group0_new = empty_group 
  }
  
  
  # 2. Getting a list of all samples that are putative cluster members.
  # Checking that the new samples appear in it
  sampleidall_file = normalizePath(file.path(ca_dir, config$filenames$all_sample_ids),
                                   mustWork = FALSE)
  sample_id_all = io_read_table_or_null(filename = sampleidall_file, header = F)
  # Doesn't exist yet if nothing has ever been added to comparative
  # analysis - nothing to cluster against yet, not an error.
  if (is.null(sample_id_all)) {
    logger::log_info("No samples in comparative analysis yet - nothing to cluster.\n")
    return(invisible())
  }
  sample_id_all = sample_id_all[1:2]
  names(sample_id_all) = names(sample_id_new)
  sample_id_new = check_id_in_id_all(sample_id_new, sample_id_all)
  if (nrow(sample_id_new) ==0) return(invisible())
  
  # If there are samples with 0 SNPs between them within the new samples, 
  # keeping just one representative:
  sample_id = remove_redundancy(sample_id_all, group = group0_new)
  
  # An initial potential 'cluster' that contains all samples 
  pgroup = data.frame(id =sample_id$id, 
                      group = rep("group_1", nrow(sample_id)),
                      stringsAsFactors = F)

  # 3. Number of cores to use
  n_cores = get_n_cores(config$parameters$nc)

  # 4. Finding potential clusters in each draft level:
  for (i in seq_len(nrow(draft_table))) {
    logger::log_info("")
    logger::log_info("\n ### draft level: ", draft_table$draft_level[i], " ###\n")

    # Checking that all the relevant samples have the position table, variant 
    # and uncovered files in this draft directory  
    sample_id = sampleid_in_draftdir(sample_id,
                                     draft_table$dir[i],
                                     mtbseq_steps[mtbseq_steps$comperative_analysis == "input",])
    
    pgroup = pgroup[pgroup$id %in% sample_id$id, ]
    
    # Finding groups that cluster in this draft level
    if (nrow(sample_id) <= 1) next
    x = find_draft_level_clusters(pgroup = pgroup, 
                                  draft_table = draft_table[i, ],
                                  sample_id = sample_id,
                                  sample_id_new = sample_id_new,
                                  mtbseq_steps = mtbseq_steps, 
                                  groupfile_name = config$filenames$cluster_file,
                                  n_cores = n_cores,
                                  ambigous_file = config$filenames$ambigous_pos, 
                                  project_dir = project_dir
                                    )
    
    # If some samples are missing draft files in this level, we pass them to the
    # next level for comparison with the same new samples to which they were supposed 
    # to be comprare in the current level.
    if (i < nrow(draft_table)) {
      missing = x$missing
      pgroup = add_missing_ids(missing_ids = missing, 
                               new_ids = sample_id_new$id, 
                               old_pgroup = pgroup, 
                               new_pgroup = x$pgroup) 
    } else pgroup = x$pgroup
    
    # Keeping only potential clusters that have at least one new sample
    pgroup = group_only_new(pgroup, sample_id_new)
    sample_id = sample_id_all[sample_id_all$id %in% pgroup$id,]
    id = remove_redundancy(sample_id$id, group = group0_new)
    sample_id = sample_id[sample_id$id %in% id,] 
    if (nrow(sample_id) <= 1) break
  }
  
  # 5. Merging the final clusters found with the original cluster of 0 distance 
  # new samples
  group = merge_groups(list(pgroup, group0_new))
  if (nrow(group) <= 1) group = empty_group
  
  # Adding information about ungrouped samples
  ungrouped = data.frame(id = setdiff(sample_id_new_all$id, group$id), group = "ungrouped")
  group = rbind(group, ungrouped)
  
  
  cluster_all_file = file.path(
    ca_dir, 
    config$dirs$all$comperative_analysis$Clusters,
    config$filenames$cluster_file)
  
 
 
  
  if (nrow(group) > 0 ) {
    # 6. Updating a file with all clusters. This read-modify-write sequence
    # is locked because cluster_all_file is shared across every project's
    # pipeline run: without the lock, two runs updating it concurrently
    # could interleave writes and corrupt it.
    io_with_lock(cluster_all_file, function() {
      x = io_list_input_files(cluster_all_file,
                              patterns = basename(cluster_all_file),
                              step_name = step_name)
      if (length(x) >0) {
        cluster_all = io_read_table(cluster_all_file)
      } else {
        cluster_all = group[0, ]
      }
      all_grouped = merge_groups(list(cluster_all[cluster_all$group != "ungrouped", ], 
                       group[group$group != "ungrouped", ]))
      all_ungrouped = merge(cluster_all[cluster_all$group == "ungrouped", ], 
                        group[group$group == "ungrouped", ], all = TRUE)
      
      cluster_all = rbind(all_grouped, all_ungrouped)
      io_update_table(df = cluster_all,
                      filename = cluster_all_file,
                      max_backups = config$parameters$max_backups)
    })

    # 7. Writing a file with clusters containing new samples in the new run dir
    io_update_table(df = group, filename = cluster_file,
                    max_backups = config$parameters$max_backups)
  } else {
    io_update_table(df = empty_group, filename = cluster_file,
                    max_backups = config$parameters$max_backups)
  }
  
  logger::log_info("\n")
  return(invisible())
}
