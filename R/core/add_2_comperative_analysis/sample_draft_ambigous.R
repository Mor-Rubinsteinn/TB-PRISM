sample_draft_ambigous = function(sampleID,
                                 snppos = NULL,
                                 draft_ambigous_file,
                                 full_bad_loci, 
                                 n_cores = 1) {
  
  
  if (!file.exists(draft_ambigous_file)) {
    io_write_tsv(data.frame(id = character(), lib = character(),
                            ambig_pos = character(), unc_pos = character()),
                 filename = draft_ambigous_file)
    
  #----------------------------------------------#
  # checking previous results for this sample in the file of full ambiguous sites
  } else {
    prev_bad_pos = io_read_big_table(draft_ambigous_file, 
                                     n_cores = n_cores, 
                                     select = 1:2, 
                                     colClasses = c(id = "character", lib = "character"))
    ind  = which(paste(prev_bad_pos$id, prev_bad_pos$lib) == paste(sampleID$ID, sampleID$LibNumber))
    
    # removing previous results for this sample from the file of ambigous sites
    for (i in rev(ind)) {
      # tmpfile must live in the same directory as the target file - file.rename()
      # fails with "Invalid cross-device link" if they're on different filesystems.
      tmpfile = file.path(dirname(draft_ambigous_file), "tmpfile.txt")
      cmd1 = paste0("head -", i, " ", shQuote(draft_ambigous_file), " > ", shQuote(tmpfile))
      x = tryCatch(system(cmd1))
      if (x != 0)
        stop(paste("command failed:\n", cmd1))
      if (i < nrow(prev_bad_pos)) {
        cmd2 = paste0("tail -", nrow(prev_bad_pos)-i-1, 
                      " ", shQuote(draft_ambigous_file), " >> ", shQuote(tmpfile))
        x = tryCatch(system(cmd2))
        if (x != 0)
          stop(paste("command failed:\n", cmd2))
      }
      file.rename(tmpfile, draft_ambigous_file)
      prev_bad_pos = prev_bad_pos[-i,]
    }
  }
  #----------------------------------------------#

  # adding new results for this sample to the file of ambigous sites,
  # restricted to positions in this draft level. The intersection with
  # snppos[[draftdir]] is done on the raw (unmerged) positions first, and
  # only the resulting subset is collapsed into "first:last" ranges -
  # merging into ranges before intersecting would compare range strings
  # against individual draft positions and never match.
  
  if (length(snppos) == 0) {
    ambig_in_draft = merge_sequential(full_bad_loci$ambig_pos)
    unc_in_draft = merge_sequential(full_bad_loci$unc_pos)
  } else {
    ambig_in_draft = merge_sequential(intersect(full_bad_loci$ambig_pos, snppos))
    unc_in_draft = merge_sequential(intersect(full_bad_loci$unc_pos, snppos))
  }
  if (length(ambig_in_draft) ==0) ambig_in_draft=0
  if (length(unc_in_draft) ==0) unc_in_draft=0
  
  io_write_tsv(df = data.frame(id = sampleID$ID, lib = sampleID$LibNumber,
                             ambig_pos = paste(ambig_in_draft, collapse= ","),
                             unc_pos = paste(unc_in_draft, collapse= ",")),
              filename = draft_ambigous_file, append = TRUE, quote = F, 
              col.names = F)
}
