add_2_drafts = function(draftdirs, 
                        sampleID, 
                        snp_pos_pattern, 
                        import_mode, 
                        subdirs) {
  
  # Copying or making symbolic links for Postion_Table and Called files from 
  # local MTBseq directory, to the full genome directory in the comperative analysis
  # directory
  draft = draftdirs[basename(draftdirs) == "full_genome"]
  logger::log_info("Adding files to ", draft, "\n")
  io_import_files(
    input_files = sampleID$postabfile,
    destination_dir = file.path(draft, subdirs["postab_dir"]),
    destination_filenames = basename(sampleID$postabfile),
    mode = import_mode, 
    step_name = "Comparative analysis")
  
  io_import_files(
    input_files = sampleID$variantfile,
    destination_dir = file.path(draft, subdirs["called_dir"]),
    destination_filenames = basename(sampleID$variantfile),
    mode = import_mode, 
    step_name = "Comparative analysis")
  
  io_import_files(
    input_files = sampleID$ucfile,
    destination_dir = file.path(draft, subdirs["called_dir"]),
    destination_filenames = basename(sampleID$ucfile),
    mode = import_mode, 
    step_name = "Comparative analysis")
  
  # For each draft level, writing Postion_Table and Called files with only relevant
  # Positions, in the directories of this draft
  draftdirs = setdiff(draftdirs, draft)
  snppos = lapply(draftdirs, function(draft) {
    snpposfile = io_list_input_files(input_files = draft,
                                     patterns = snp_pos_pattern)
    io_read_table(filename = snpposfile, header = F, col.names = "pos")
  })
  names(snppos) = draftdirs
  
  for (i in seq_len(nrow(sampleID))) {
    logger::log_info("Writing drafts for", sampleID$ID[i], "\n")
    postab_data = io_read_table(sampleID$postabfile[i])
    variant_data = io_read_table(sampleID$variantfile[i])
    uc_data = io_read_table(sampleID$ucfile[i])
    postabfile = basename(sampleID$postabfile[i])
    variantfile = basename(sampleID$variantfile[i])  
    ucfile = basename(sampleID$ucfile[i])
    for (draft in draftdirs)  {
      io_write_tsv(df = postab_data[postab_data$`#Pos` %in% snppos[[draft]]$pos, ], 
                       filename = file.path(draft, subdirs["postab_dir"], postabfile))
      io_write_tsv(df = variant_data[variant_data$`#Pos` %in% snppos[[draft]]$pos, ], 
                       filename = file.path(draft, subdirs["called_dir"], variantfile))
      io_write_tsv(df = uc_data[uc_data$`#Pos` %in% snppos[[draft]]$pos, ], 
                       filename = file.path(draft, subdirs["called_dir"], ucfile))
    }
  }
}
