#' Write one sample's draft-level files and record its ambiguous sites at each level
#'
#' Reads the sample's full-genome position table, called-variant, and
#' uncovered-position files, computes its "bad loci" (uncovered, ambiguous,
#' or non-SNP-variant positions - see [sample_bad_loci()]), records that in
#' the full-genome ambiguous-sites file (see [sample_draft_ambigous()]),
#' then for each draft level: subsets the position/variant/uncovered tables
#' down to that level's genomic positions, renumbers `#Pos` to the draft
#' level's local (1-based, contiguous) coordinate system, writes the
#' resulting draft-level files, and updates that level's ambiguous-sites
#' record for this sample.
#'
#' @param draftdirs Character vector of paths to every non-full-genome
#'   draft-level directory to write files into.
#' @param sampleID A one-row data.frame/list with elements `ID`,
#'   `LibNumber`, `postabfile`, `variantfile`, and `ucfile` (paths to the
#'   sample's full-genome files).
#' @param subdirs Named character vector giving the position-table and
#'   called-files subdirectory names, with elements `postab_dir` and
#'   `called_dir`.
#' @param snppos A named list, one element per draft directory in
#'   `draftdirs`, each a vector of the genomic positions included at that
#'   draft level.
#' @param ambigous_file_full Path to the full-genome level's ambiguous-sites
#'   file.
#' @param postab_colClasses Named `colClasses` vector used when reading the
#'   position table, for [io_read_big_table()].
#' @param uc_colClasses Named `colClasses` vector used when reading the
#'   uncovered-position table, for [io_read_big_table()].
#' @param n_cores Number of cores to use when reading large per-sample
#'   tables.
#' @return `NULL`, invisibly (via the implicit result of the final loop);
#'   called for its side effect of writing files under `draftdirs` and
#'   `ambigous_file_full`.
#' @noRd
add_sample_2_drafts = function(draftdirs,
                               sampleID, 
                               subdirs,
                               snppos,
                               ambigous_file_full,
                               postab_colClasses, 
                               uc_colClasses, 
                               n_cores = 1) {
  
  logger::log_info("Adding ", sampleID$ID, " to comparative analysis\n")
  
  # Reading position_table and called files in the full genome level
  postab_data = io_read_big_table(sampleID$postabfile, 
                                  n_cores = n_cores, 
                                  colClasses = postab_colClasses)
  variant_data = io_read_table(sampleID$variantfile)
  uc_data = io_read_big_table(sampleID$ucfile, 
                              n_cores = n_cores, 
                              colClasses = uc_colClasses)
  postabfile = basename(sampleID$postabfile)
  variantfile = basename(sampleID$variantfile)  
  ucfile = basename(sampleID$ucfile)
  

  # Keeping a record of the sites with no cover, ambiguous call, or non-SNP variant
  # If this fails for some reason, the output is NA
  logger::log_info(paste("Finding uncovered genomic positions,", 
                         "positions with ambiguous calls and non-SNP variants"))
  bad_loci = sample_bad_loci(pt = postab_data, unc_pos = uc_data$`#Pos`)
  sample_draft_ambigous(sampleID = sampleID, 
                        draft_ambigous_file = ambigous_file_full, 
                        full_bad_loci = bad_loci, 
                        n_cores = n_cores)
  
  
  logger::log_info("Writing drafts for ", sampleID$ID)
  for (draft in draftdirs)  {
    
    logger::log_info(basename(draft))
    # Draft-level position table
    draft_pt = postab_data[postab_data$`#Pos` %in% snppos[[draft]], ]
    pos = which(snppos[[draft]] %in% draft_pt$`#Pos`)
    
    # Rows sharing an original #Pos (multi-base insertions) all take the
    # renumbered value of their base row. Using pos[cumsum(!d)] (rather than
    # assigning draft_pt$`#Pos`[d] from draft_pt$`#Pos`[which(d)-1]) avoids a vectorized-
    # assignment bug where a 2nd+ consecutive duplicate row would read the
    # still-unrenumbered value of the previous duplicate row.
    d = duplicated(draft_pt$`#Pos`)
    draft_pt$`#Pos` = pos[cumsum(!d)]
    io_write_tsv(df = draft_pt, 
                 filename = file.path(draft, subdirs["postab_dir"], postabfile))
    
    # Draft-level uncovered table
    draft_uc = uc_data[uc_data$`#Pos` %in% snppos[[draft]], ]
    draft_uc$`#Pos` = which(snppos[[draft]] %in% draft_uc$`#Pos`)
    io_write_tsv(df = draft_uc, 
                 filename = file.path(draft, subdirs["called_dir"], ucfile))
    
    # Draft-level variant table
    draft_v = variant_data[variant_data$`#Pos` %in% snppos[[draft]], ]
    pos = which(snppos[[draft]] %in% draft_v$`#Pos`)
    d = duplicated(draft_v$`#Pos`)
    draft_v$`#Pos` = pos[cumsum(!d)]
    io_write_tsv(df = draft_v, 
                 filename = file.path(draft, subdirs["called_dir"], variantfile))
    
    # Updating the file of ambiguous sites for this sample
    draft_ambigous_file = file.path(draft, basename(ambigous_file_full))
    draft_ambigous = sample_draft_ambigous(sampleID = sampleID, 
                                           snppos = snppos[[draft]], 
                                           draft_ambigous_file = draft_ambigous_file, 
                                           full_bad_loci = bad_loci,
                                           n_cores = n_cores)
  }
}
