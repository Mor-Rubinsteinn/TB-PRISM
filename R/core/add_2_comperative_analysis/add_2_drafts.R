#' Add a batch of samples' data into every comparative-analysis draft-level directory
#'
#' First copies (or symlinks, depending on `import_mode`) each sample's
#' full-genome position table, called-variant, and uncovered-position files
#' into the `full_genome` draft directory. Then, for every other draft
#' level, reads that level's list of included genomic positions once (not
#' per-sample), and calls [add_sample_2_drafts()] once per sample to derive
#' and write that sample's draft-level-restricted files and update its
#' ambiguous-sites record at each level.
#'
#' @param draftdirs Character vector of paths to every draft-level
#'   directory (including `full_genome`) under the comparative-analysis
#'   directory.
#' @param sampleID A data.frame, one row per sample, with columns `ID`,
#'   `LibNumber`, `postabfile` (path to the sample's full-genome position
#'   table), `variantfile` (path to its called-variant file), and `ucfile`
#'   (path to its uncovered-position file).
#' @param snppos_files Named character vector, one absolute file path per
#'   non-`full_genome` element of `draftdirs` (named by that draft dir's
#'   path), giving that draft level's list of included genomic positions -
#'   externally-curated reference data (see `dependencies/draft_table.tsv`'s
#'   `snp_positions_file` column), not something under `draftdirs` itself.
#' @param import_mode How to bring the full-genome files into the
#'   comparative-analysis directory (e.g. copy vs. symlink); passed through
#'   to [io_import_files()].
#' @param subdirs Named character vector giving the position-table and
#'   called-files subdirectory names, with elements `postab_dir` and
#'   `called_dir`.
#' @param ambigous_file File name of the ambiguous-sites table, appended to
#'   `full_dir` to build the full-genome level's ambiguous-sites file path.
#' @param n_cores Number of cores to use when reading large per-sample
#'   tables.
#' @return `NULL`, invisibly (via the implicit result of the final loop);
#'   called for its side effect of writing files under `draftdirs`.
#' @noRd
add_2_drafts = function(draftdirs,
                        sampleID,
                        snppos_files,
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
    snpposfile = snppos_files[[draft]]
    # A draft level's set of included genomic positions is
    # externally-curated reference data with no sensible default (see
    # dependencies/draft_table.tsv's snp_positions_file column and the
    # matching files under dependencies/) - without this check, a missing
    # one crashed with a confusing, low-level "invalid 'description'
    # argument" from deep inside read.delim(), instead of a message
    # pointing at the real problem.
    if (is.null(snpposfile) || !file.exists(snpposfile))
      log_abort(step_name = "Comparative analysis", msg = paste0(
        "SNP positions file ", snpposfile, " (for draft level ", draft,
        ") is missing. This draft level's set of included genomic ",
        "positions must be placed in dependencies/ before samples can be ",
        "added to it."))
    io_read_table(filename = snpposfile, header = F, col.names = "pos")[[1]]
  })
  names(snppos) = draftdirs

  # Position_Tables/Called subdirectories, unlike full_dir's (auto-created
  # by io_import_files() above), aren't created automatically anywhere -
  # every write below goes through io_write_tsv(), which (unlike
  # io_import_files()) doesn't create its destination directory. Create
  # them once up front so a draft directory that so far holds only its
  # required SNP-positions file doesn't crash on the first sample written
  # to it.
  for (draft in draftdirs) {
    io_create_dirs(file.path(draft, subdirs["postab_dir"]))
    io_create_dirs(file.path(draft, subdirs["called_dir"]))
  }
  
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