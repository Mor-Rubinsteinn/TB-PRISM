add_2_drafts = function(draftdirs, 
                        sampleID, 
                        snp_pos_pattern, 
                        import_mode, 
                        subdirs, 
                        ambigous_file, 
                        n_cores = 1) {
  
  # Copying or making symbolic links for Position_Table and Called files from 
  # local MTBseq directory, to the full genome directory in the comparative analysis
  # directory
  full_dir = draftdirs[basename(draftdirs) == "full_genome"]
  logger::log_info("Adding files to ", full_dir, "\n")
  io_import_files(
    input_files = sampleID$postabfile,
    destination_dir = file.path(full_dir, subdirs["postab_dir"]),
    destination_filenames = basename(sampleID$postabfile),
    mode = import_mode, 
    step_name = "Comparative analysis")
  
  io_import_files(
    input_files = sampleID$variantfile,
    destination_dir = file.path(full_dir, subdirs["called_dir"]),
    destination_filenames = basename(sampleID$variantfile),
    mode = import_mode, 
    step_name = "Comparative analysis")
  
  io_import_files(
    input_files = sampleID$ucfile,
    destination_dir = file.path(full_dir, subdirs["called_dir"]),
    destination_filenames = basename(sampleID$ucfile),
    mode = import_mode, 
    step_name = "Comparative analysis")
  
  # Getting the genomic positions of each draft level. For each draft level, 
  # we need to write Position_Table and Called files with only relevant
  # positions, in the directories of this draft
  draftdirs = setdiff(draftdirs, full_dir)
  snppos = lapply(draftdirs, function(draft) {
    snpposfile = io_list_input_files(input_files = draft,
                                     patterns = snp_pos_pattern, 
                                     step_name = "Comparative analysis")
    io_read_table(filename = snpposfile, header = F, col.names = "pos")[[1]]
  })
  names(snppos) = draftdirs
  
  postab_colClasses = rep("integer", 21)
  postab_colClasses[3] = "character"
  names(postab_colClasses) = c("#Pos", "Insindex", "RefBase", 
                               "As", "Cs", "Gs", "Ts", "Ns", "GAPs", 
                               "as", "cs", "gs", "ts", "ns", "gaps", 
                               "Aqual_20", "Cqual_20", "G_qual_20", "Tqual_20", 
                               "Nqual_20", "GAPqual_20")

  uc_colClasses = rep("integer", 17)
  uc_colClasses[c(3:5, 12:17)] = "character"
  names(uc_colClasses) = c("#Pos", "Insindex", "Ref", "Type", "Allel", 
                           "CovFor", "CovRev", "Qual20", "Freq", "Cov", 
                           "Subst", "Gene", "GeneName", "Product", 
                           "ResistanceSNP", "PhyloSNP", "InterestingRegion")
  
  # Ambiguous sites file
  ambigous_file_full = file.path(full_dir, ambigous_file)

  for (i in seq_len(nrow(sampleID))) {
    add_sample_2_drafts(draftdirs = draftdirs, 
                        sampleID = sampleID[i,], 
                        subdirs = subdirs, 
                        snppos = snppos, 
                        ambigous_file_full = ambigous_file_full, 
                        postab_colClasses = postab_colClasses, 
                        uc_colClasses = uc_colClasses, 
                        n_cores = n_cores)
    }
}