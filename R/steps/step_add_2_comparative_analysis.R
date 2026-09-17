#' Add samples to the comparative analysis pool
#'
#' Filters samples by minimum genome coverage depth, then copies (or symlinks)
#' the per-sample position tables and called-variant files into each draft-level
#' subdirectory of the project-wide comparative analysis directory. Samples
#' already present from a previous run are handled according to
#' `config$parameters$already_in_ca`. Updates the master sample ID list.
#'
#' @param config Named list of pipeline configuration loaded from the YAML
#'   files in `inst/dependencies/` (see [load_config()]).
#' @param draft_table `data.frame` defining the draft levels and their
#'   parameters, as read from `draft_table.tsv` - in particular, its
#'   `snp_positions_file` column names each draft level's genomic-positions
#'   file under `pipeline_dir/dependencies/`.
#' @param pipeline_dir Path to the root of the tbprism installation.
#' @param project_dir Path to this sequencing run's project directory.
#'
#' @return Invisibly returns `NULL`.
#' @export
step_add_2_comparative_analysis = function(config, draft_table, pipeline_dir, project_dir) {
  
  step_name = "Step: Add samples to comparative analysis"

  # 1. Get metadata
  projectwd = normalizePath(file.path(
    project_dir,
    config$dirs$this_project$mtbseq_dir))

  metadatafile = file.path(
    projectwd,
    config$filenames$mtbseq_sampleid)
  
  if (!file.exists(metadatafile)){
    logger::log_info("No samples to add to comparative analysis\n")
    return(invisible())
  }
  
  metadata = io_read_table(filename = metadatafile, header = FALSE)
  names(metadata)[1:2] = c("ID", "LibNumber")
  if (nrow(metadata) < 1) {
    logger::log_info("No samples to add to comparative analysis\n")
    return(invisible())
  }


  # 2. Filter samples by coverage depth median
  statfile =
    normalizePath(
      file.path(projectwd,
                config$dirs$mtbseq$statistics,
                config$filenames$mtbseq_statistics))

  statistics = io_read_table(statfile)
  metadata = filter_by_cover(metadata = metadata,
                             statistics = statistics,
                             min_cover = config$parameters$cutoffs$min_cover,
                             include_policy = config$parameters$comparative_analysis_include_policy)

  if (nrow(metadata) < 1) {
    logger::log_info("No samples to add to comparative analysis\n")
    return(invisible())
  }
  
  # 3. File created by MTBseq
  called_dir = normalizePath(file.path(projectwd,
                                       config$dirs$mtbseq$called))
  variantfiles = io_list_input_files(input_files = called_dir,
                                     patterns = config$filename_patterns$called_varaint, 
                                     step_name = step_name)
  variantfiles = sort_files_by_id(ID = metadata$ID,
                                  filelist = variantfiles)
  ucfiles = io_list_input_files(input_files = called_dir,
                                patterns = config$filename_patterns$called_uncovered, 
                                step_name = step_name)
  ucfiles = sort_files_by_id(ID = metadata$ID,
                             filelist = ucfiles)

  postab_dir = normalizePath(file.path(projectwd,
                                       config$dirs$mtbseq$position_table))
  postabfiles = io_list_input_files(input_files = postab_dir,
                                    patterns = config$filename_patterns$pos_tab, 
                                    step_name = step_name)
  postabfiles = sort_files_by_id(ID = metadata$ID,
                                 filelist = postabfiles)

  metadata = cbind(metadata, data.frame(postabfile = postabfiles,
                                        variantfile = variantfiles,
                                        ucfile = ucfiles))

  
  # 4. Check if these samples are already in comparative analysis
  ca_dir = file.path(
      config$dirs$master_dir, config$dirs$all$comperative_analysis$topdir)
  # Created here, not left to io_import_files()'s implicit mkdir inside
  # add_2_drafts() below: check_if_already_in_ca() runs first and would
  # otherwise normalizePath() a not-yet-existing path on a master_dir
  # that's never had comparative analysis data added to it before.
  io_create_dirs(ca_dir)
  ca_dir = normalizePath(ca_dir)
  # mustWork = FALSE: dirs_all's own subdirectories (full_genome/Called,
  # full_genome/Position_Tables) may still not exist yet at this point -
  # add_2_drafts() only creates them once it actually has samples to add -
  # so resolving them here is best-effort, not a guarantee they exist.
  dirs_all = normalizePath(
    file.path(ca_dir,
              config$dirs$all$comperative_analysis$draftdirs$full_genome,
              config$dirs$mtbseq[c("called", "position_table")]),
    mustWork = FALSE)

  prev_dir = check_if_already_in_ca(metadata = metadata,
                                    dirs = dirs_all,
                                    patterns = config$filename_patterns)
  if (length(prev_dir) >0) {
    # Ignoring samples from the current directory that were already added
    x = names(which(sapply(prev_dir, function(x) all(x == projectwd))))
    metadata = metadata[!metadata$ID %in% x, ]
    prev_dir = prev_dir[!names(prev_dir) %in% x]
    
    # Choosing what to do with files already present from previous runs
    metadata =  already_in_ca_decide(metadata = metadata,
                                     prev_dir = prev_dir,
                                     already_in_ca = config$parameters$already_in_ca)
  }
  if (nrow(metadata) == 0)
    return(invisible())
  

  # 5. Adding new samples to the 'Position_Tables' and 'Called' sub-directories,
  # and to the file of ambiguous positions in each draft directory.
  # mustWork = FALSE: a draft directory doesn't exist until add_2_drafts()
  # below creates it (its Position_Tables/Called subdirectories are created
  # there too) - normalizePath() shouldn't warn ahead of that.
  draftdirs = normalizePath(file.path(ca_dir,
                                      config$dirs$all$comperative_analysis$draftdirs),
                            mustWork = FALSE)

  # Each non-full-genome draft level's set of included genomic positions is
  # externally-curated reference data with no sensible default - canonical
  # copies ship under pipeline_dir/dependencies/draft_genomes/ (see
  # draft_table.tsv's snp_positions_file column) and are read directly from
  # there, rather than needing to be separately placed under every
  # master_dir. The fullgenome row's snp_positions_file is blank (it isn't
  # restricted to a position subset), which is what excludes it here.
  draft_rows = draft_table[nzchar(draft_table$snp_positions_file), ]
  snppos_files = file.path(pipeline_dir, "dependencies", "draft_genomes", draft_rows$snp_positions_file)
  names(snppos_files) = normalizePath(file.path(ca_dir, draft_rows$dir), mustWork = FALSE)

  n_cores = get_n_cores(config$parameters$nc)
  add_2_drafts(draftdirs = draftdirs,
               sampleID = metadata,
               snppos_files = snppos_files,
               import_mode = config$parameters$import_mode,
               subdirs = c(postab_dir = config$dirs$mtbseq$position_table,
                           called_dir = config$dirs$mtbseq$called),
               ambigous_file = config$filenames$ambigous_pos,
               n_cores = n_cores
               )

  # 6. Only now that add_2_drafts() has actually written every draft-level
  # file for these samples, record them in the master "all sample IDs"
  # list. Writing this earlier (as this step used to, right after step 3)
  # let the list claim a sample was in comparative analysis even when
  # something failed or aborted between there and here (a crash partway
  # through add_2_drafts()'s per-sample loop, or already_in_ca_decide()
  # calling stop() under the "quit" policy) - step_find_clusters() trusts
  # this list to know which draft-level files to look for, so a sample
  # listed here without its files actually written gets silently dropped
  # from cluster detection (via a buried log_warn in
  # sampleid_in_draftdir()), not loudly flagged, until an operator
  # notices and reruns this step to completion.
  sampleidall_file = file.path(ca_dir, config$filenames$all_sample_ids)
  sampleIDall = io_read_table_or_null(filename = sampleidall_file,
                              header = FALSE,
                              col.names = names(metadata)[1:2])
  # Doesn't exist yet on a master_dir with nothing in comparative analysis
  # so far - not an error, just nothing to merge this run's samples into.
  if (is.null(sampleIDall)) sampleIDall = metadata[0, 1:2]
  sampleIDall = sampleIDall[!sampleIDall$ID %in% metadata$ID, ]
  sampleIDall = rbind(sampleIDall, metadata[1:2])
  io_write_tsv(df = sampleIDall, filename = sampleidall_file, col.names = F)

  logger::log_info("\n")
  return(invisible())
}
