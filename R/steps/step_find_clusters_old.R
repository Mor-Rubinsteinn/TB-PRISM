# A function for comparing the newly sequenced samples to 
# all previously sequenced samples and finding clusters.  
# Since comparisons take a lot of time, it is done in progressivly 
# higher and higher resolution.
# In the first step, a fast comparison is made, based on the 
# only 62 genomic positions. Clusters found in this step, are then 
# filtered by comparing based on the next level of draft, containing more 
# genomic positions and so on. Only clusters remaining in the final step 
# are compared using the whole genome.
# Durig the proess, in each draft level, this step keeps a record of all 
# samples with zero differences between them is made.
# It also keeps a record of clusters with cutoff number of SNPs between them for 
# the full genome level. 
# Finally, the cluters containig samples from the current run are kept in the 
# current project directory

step_find_clusters = function(config, 
                              draft_table, 
                              ca_dir_file
                              ) {
  
  step_name = "Step: Finding clusters"
  message(step_name)
  
  empty_group = data.frame(id=character(), group = character(), stringsAsFactors = F)
   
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
                          ca_dir_file$file_pattern[ca_dir_file$file_type == "matrix"] |>
                          stringr::str_replace("<project>", "") |>
                          stringr::str_replace("<nsamples>", "[0-9]+"))
                   
  if (length(matrixfile) >0){
    mat = io_read_distmatrix(matrixfile)
    group_new = matrix2cluster(mat, cutoff = 0)
  } else {
    group_new = empty_group 
  }
  
  # 2. Getting a list of all samples that are putative cluster members. 
  # Checking that the new samples appear in it
  ca_dir = normalizePath(file.path("..", "..", 
                                   config$dirs$all$comperative_analysis$topdir))
  sampleidall_file = normalizePath(file.path(ca_dir, config$filenames$all_sample_ids))
  sample_id_all = io_read_table(filename = sampleidall_file, header = F)
  sample_id_all = sample_id_all[1:2]
  names(sample_id_all) = names(sample_id_new)
  sample_id_new = check_id_in_id_all(sample_id_new, sample_id_all)
  if (nrow(sample_id_new) ==0) return(invisible())
  
  # 3. Number of cores to use
  n_cores = get_n_cores(config$parameters$nc)

  # 4. Finding potential clusters in each draft level:
  sample_id <- sample_id_all
  
  # An initial potential 'cluster' that contains all samples 
  pgroup = data.frame(id =sample_id$id, 
                      group = rep("group_1", nrow(sample_id)),
                      stringsAsFactors = F)

  
  # Adding the full path to the table with parameter for different draft levels
  draft_table$dir = normalizePath(
    file.path("..", "..", 
              config$dirs$all$comperative_analysis$topdir, 
              draft_table$dir))
  
  # # A directory name and file names for a directory of clusters 
  # # with zero SNPs within them from previous runs. When ever we want to compare
  # # our samples to the samples in these clutsers, it's enough to 
  # # compare them to only one representative from each of these clusters.
  # Clusters_0SNPs = list(
  #   dir = config$dirs$all$comperative_analysis$Clusters_0SNPs,
  #   filename = config$filenames$cluster_file,
  #   filename_w_date = config$filenames$cluster_file_date)
  
  # # Input files for MTBseq comparative analysis 
  # input_files = data.frame(dir = c(config$dirs$mtbseq$position_table, 
  #                                   config$dirs$mtbseq$called, 
  #                                   config$dirs$mtbseq$called), 
  #                           pattern = c(config$filename_patterns$pos_tab, 
  #                                       config$filename_patterns$called_varaint, 
  #                                       config$filename_patterns$called_uncovered))
  # 
  # # Output files for MTBseq comparative analysis 
  # output_files = data.frame(dir = c(config$dirs$mtbseq$, 
  #                                  config$dirs$mtbseq$called, 
  #                                  config$dirs$mtbseq$called), 
  #                          pattern = c(config$filename_patterns$pos_tab, 
  #                                      config$filename_patterns$called_varaint, 
  #                                      config$filename_patterns$called_uncovered))
  # 
  
  # # Input files for MTBseq comparative analysis 
  # input_files = ca_dir_file[ca_dir_file$comperative_analysis == "input",]
  # # Output files of MTBseq comparative analysis 
  # output_files = ca_dir_file[ca_dir_file$comperative_analysis == "output",]
  
  
    
  
  for (i in 1:nrow(draft_table)) {
    cat("\n ###", draft_table$draft_name[i], "###\n")
    # draftdir = draft_table$dir[i]
    
    # Checking that all the relevant samples have the position table, variant 
    # and uncovered files in this draft directory  
    # sample_id = sampleid_in_draftdir(sample_id, 
    #                                  draft_table$dir[i],
    #                                  needed_files)
    # 
    sample_id = sampleid_in_draftdir(sample_id,
                                     draft_table$dir[i],
                                     ca_dir_file[ca_dir_file$comperative_analysis == "input",])
    
    if (nrow(sample_id) ==0) break
    pgroup = pgroup[pgroup$id %in% sample_id$id, ]
    
    pgroup = find_draft_level_clusters(pgroup = pgroup, 
                                       draft_table = draft_table[i, ]
                                       sample_id = sample_id,
                                       sample_id_new = sample_id_new,
                                       ca_dir_file = ca_dir_file, 
                                       n_cores = n_cores
                                                           )
    
    if (nrow(pgroup) == 0) break
    sample_id = sample_id_all[sample_id_all$id %in% pgroup$id,]
  }
}
