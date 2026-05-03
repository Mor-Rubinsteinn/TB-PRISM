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
#'
#' @return Invisibly returns `NULL`.
#' @export
step_find_clusters = function(config,
                              draft_table,
                              mtbseq_steps
                              ) {
  
  # step_name = "Step: Finding clusters"
  # message(step_name)
  
  projectwd = getwd()
  empty_group = data.frame(id=character(), group = character(), stringsAsFactors = F)
  # Adding the full path to the table with parameter for different draft levels
  ca_dir = normalizePath(
    file.path("..", "..", 
              config$dirs$all$comperative_analysis$topdir))
  draft_table$dir = normalizePath(
    file.path(ca_dir, 
              draft_table$dir))
  
  # 1. Getting the newly sequenced sample IDs and checking if any of them are 
  # identical
  sampleidfile = normalizePath(file.path(config$dirs$this_project$project_dir,
                           config$filenames$mtbseq_sampleid))
  sample_id_new <-  io_read_table(filename = sampleidfile, header = F, 
                                  col.names = c("id", "lib"))
  project_group_dir = normalizePath(file.path(config$dirs$this_project$project_dir,
                                              config$dirs$this_project$mtbseq_dir, 
                                              "Groups"))
  matrixfile = 
    io_list_input_files(project_group_dir, patterns = 
                          mtbseq_steps$file_pattern[mtbseq_steps$file_type == "matrix"] |>
                          stringr::str_replace("<project>", "") |>
                          stringr::str_replace("<nsamples>", "[0-9]+"))
                   
  if (length(matrixfile) >0) {
    matlist = lapply(matrixfile, function(distmatfile)
      io_read_distmatrix(distmatfile))
    newgroups0 = lapply(matlist, matrix2cluster, cutoff = 0)
    group0_new = merge_groups(newgroups0)
  } else {
    group0_new = empty_group 
  }
  
  # If there are samples with 0 SNPs between them within the new samples, 
  # keepin just one representative:
  ids = remove_redundancy(sample_id_new, group = group0_new)
  
  # 2. Getting a list of all samples that are putative cluster members. 
  # Checking that the new samples appear in it
  sampleidall_file = normalizePath(file.path(ca_dir, config$filenames$all_sample_ids))
  sample_id_all = io_read_table(filename = sampleidall_file, header = F)
  sample_id_all = sample_id_all[1:2]
  names(sample_id_all) = names(sample_id_new)
  sample_id_new = check_id_in_id_all(sample_id_new, sample_id_all)
  if (nrow(sample_id_new) ==0) return(invisible())
  
  sample_id <- sample_id_all[!(sample_id_all$id %in% ids), ] 
  
  # An initial potential 'cluster' that contains all samples 
  pgroup = data.frame(id =sample_id$id, 
                      group = rep("group_1", nrow(sample_id)),
                      stringsAsFactors = F)

  # 3. Number of cores to use
  n_cores = get_n_cores(config$parameters$nc)

  # 4. Finding potential clusters in each draft level:
  for (i in seq_len(nrow(draft_table))) {
    logger::log_info("\n ###", draft_table$draft_level[i], "###\n")

    # Checking that all the relevant samples have the position table, variant 
    # and uncovered files in this draft directory  
    sample_id = sampleid_in_draftdir(sample_id,
                                     draft_table$dir[i],
                                     mtbseq_steps[mtbseq_steps$comperative_analysis == "input",])
    
    if (nrow(sample_id) ==0) break
    pgroup = pgroup[pgroup$id %in% sample_id$id, ]
    
    # Finding groups that cluster in this draft level
    pgroup = find_draft_level_clusters(pgroup = pgroup, 
                                       draft_table = draft_table[i, ],
                                       sample_id = sample_id,
                                       sample_id_new = sample_id_new,
                                       mtbseq_steps = mtbseq_steps, 
                                       groupfile_name = config$filenames$cluster_file,
                                       n_cores = n_cores
                                                           )
    # Keeping only potential clusters that have at least one new sample
    pgroup = group_only_new(pgroup, sample_id_new)
    if (nrow(pgroup) == 0) break
    sample_id = sample_id_all[sample_id_all$id %in% pgroup$id,]
  }
  
  # 5. Merging the final clusters found with the original cluster of 0 distance 
  # new samples
  group = merge_groups(list(pgroup, group0_new))
  if (nrow(group) ==0) return(invisible())
  
  # 6. Updating a file with all clusters
  if (i == nrow(draft_table)) {
    cluster_all_file = file.path(
      ca_dir, 
      "Clusters", 
      config$filenames$cluster_file)
    
    x = io_list_input_files(cluster_all_file, 
                            patterns = basename(cluster_all_file))
    if (length(x) >0) {
      cluster_all = io_read_table(cluster_all_file)
    } else {
      cluster_all = group[0, ]
    }
    cluster_all = merge_groups(list(cluster_all, group))
    io_update_cluster(cluster_all, cluster_all_file)
      
    # 7. Writing a file with clusters containing new samples in the new run dir
    cluster_file = file.path(projectwd, 
                             basename(dirname(cluster_all_file)),
                             basename(cluster_all_file))  
    io_update_cluster(group, cluster_file)
  }
  
  logger::log_info("\n")
  return(invisible())
}
