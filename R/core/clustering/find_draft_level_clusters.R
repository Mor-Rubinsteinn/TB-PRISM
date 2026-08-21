# For a certain draft level, computing clusters containig the new samples
# in this level
# Inputs:
    # pgroup  - a data.frame of potential clusters with two variables:
    #   id = sample IDs,
    #   group = the potential cluster this sample belongs to. 
    # draft_table  - a one row data.frame of information abount the current 
    #     draft level, with variables: 
        # draft_level = level name
        # n_sites = number of site in the draft genome in this level
        # dir = directory in which this level 'lives'
        # reference_name = names of the reference genome
        # window = If more than one variant occurs within this window in the
        #  same sample, the positions will be excluded
        # maxdist = SNP distance that is used to classify samples into groups of samples, using agglomerative clustering
        # runtime_intercept = Used for estimating relative runtime. The relative
        #   time which is constant and not dependent on the number of samples. 
        # runtime_nsample = Used for estimating relative runtime. The coeficient 
        #  of the number of samples, it's approximatly correlated with the time 
        #   it takes to build the Joint table.
        # runtime_nsamples_squaredraft_level = Used for estimating relative 
        #   runtime. the coeficient of the square of the number of samples, 
        #   it's approximatly correlated with the time it takes to calculate 
        #   pair-wise distances.
    # sample_id   - a data.frame with two variables:
    #   id = sample IDs,
    #   lib = library number (e.g. S12)
    # sample_id_new = a data.frame with only new sample IDs,
    # mtbseq_steps =  a data.frame listing directories, file names and file names 
    #       patterns needed for the run or created by it:
        # dir = dir name
        # file_type = the type of file (what it's function is)
        # file_pattern = string pattern of file name
        # comperative_analysis = Is it an input, an output (that may be deleted)
        #  in future runs, or a final output.
    # n_cores = Number of cores for parallel run.
#
# 
# pgroup  - a data.frame of clusters with two variables:
#   id = sample IDs,
#   group = the potential cluster this sample belongs to. 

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
  
  logger::log_info(paste("Leaving only one representative from each group", 
                         "of samples, which were found to be identical in", 
                         "the current draft level in previous runs."))
  
  clusterdir0 = file.path(draft_table$dir, "Clusters_0SNPs")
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
