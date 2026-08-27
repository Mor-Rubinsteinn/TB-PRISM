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
#'
#' @return Invisibly returns `NULL`.
#' @export
step_add_2_comparative_analysis = function(config, project_dir) {
  
  step_name = "Step: Add samples to comparative analysis"

  # 1. Get metadata
  projectwd = normalizePath(file.path(
    project_dir,
    config$dirs$this_project$mtbseq_dir))

  metadatafile = file.path(
    projectwd,
    config$filenames$mtbseq_sampleid)
  metadata = io_read_table(filename = metadatafile, header = FALSE)
  names(metadata)[1:2] = c("ID", "LibNumber")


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

  
  # 4. Adding the new sample names to a file with all previous sample names
  ca_dir = normalizePath(
    file.path(
      config$dirs$master_dir, config$dirs$all$comperative_analysis$topdir))
  sampleidall_file = file.path(ca_dir, config$filenames$all_sample_ids)
  sampleIDall = io_read_table(filename = sampleidall_file,
                              header = FALSE,
                              col.names = names(metadata)[1:2])
  sampleIDall = sampleIDall[!sampleIDall$ID %in% metadata$ID, ]
  sampleIDall = rbind(sampleIDall, metadata[1:2])
  io_write_tsv(df = sampleIDall, filename = sampleidall_file, col.names = F)
  
  # 5. Check if these samples are already in comparative analysis
  dirs_all = normalizePath(
    file.path(ca_dir,
              config$dirs$all$comperative_analysis$draftdirs$full_genome,
              config$dirs$mtbseq[c("called", "position_table")]))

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
  

  # 6. Adding new samples to the 'Position_Tables' and 'Called' sub-directories,
  # and to the file of ambiguous positions in each draft directory.
  draftdirs = normalizePath(file.path(ca_dir,
                                      config$dirs$all$comperative_analysis$draftdirs))
  
  n_cores = get_n_cores(config$parameters$nc)
  add_2_drafts(draftdirs = draftdirs,
               sampleID = metadata,
               snp_pos_pattern = config$filename_patterns$snp_positions,
               import_mode = config$parameters$import_mode,
               subdirs = c(postab_dir = config$dirs$mtbseq$position_table,
                           called_dir = config$dirs$mtbseq$called),
               ambigous_file = config$filenames$ambigous_pos, 
               n_cores = n_cores
               )

  logger::log_info("\n")
  return(invisible())
}
