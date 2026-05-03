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
step_add_2_comparative_analysis = function(config) {
  # step_name = "Step: Add samples to comparative analysis"
  # logger::log_info(step_name)

  # 1. Get metadata
  metadatafile = file.path(
    normalizePath(file.path(
      config$dirs$this_project$project_dir,
      config$dirs$this_project$mtbseq_dir)),
    config$filenames$mtbseq_sampleid)
  metadata = io_read_table(filename = metadatafile, header = FALSE)
  names(metadata)[1:2] = c("ID", "Lib")


  # 2. Filter samples by coverage depth median
  statfile =
    normalizePath(
      file.path(config$dirs$this_project$project_dir,
                config$dirs$this_project$mtbseq_dir,
                "Statistics",
                "Mapping_and_Variant_Statistics.tab"))

  statistics = io_read_table(statfile)
  metadata = filter_by_cover(metadata = metadata,
                             statistics = statistics,
                             min_cover = config$parameters$cutoffs$min_cover,
                             include_policy = config$parameters$comparative_analysis_include_policy)

  # 3. File created by MTBseq
  called_dir = normalizePath(file.path(config$dirs$this_project$project_dir,
                                       config$dirs$this_project$mtbseq_dir,
                                       "Called"))
  variantfiles = io_list_input_files(input_files = called_dir,
                                     patterns = config$filename_patterns$called_varaint)
  variantfiles = sort_files_by_id(ID = metadata$ID,
                                  filelist = variantfiles)
  ucfiles = io_list_input_files(input_files = called_dir,
                                patterns = config$filename_patterns$called_uncovered)
  ucfiles = sort_files_by_id(ID = metadata$ID,
                             filelist = ucfiles)

  postab_dir = normalizePath(file.path(config$dirs$this_project$project_dir,
                                       config$dirs$this_project$mtbseq_dir,
                                       "Position_Tables"))
  postabfiles = io_list_input_files(input_files = postab_dir,
                                    patterns = config$filename_patterns$pos_tab)
  postabfiles = sort_files_by_id(ID = metadata$ID,
                                 filelist = postabfiles)

  metadata = cbind(metadata, data.frame(postabfile = postabfiles,
                                        variantfile = variantfiles,
                                        ucfile = ucfiles))


  # 4. Check if these samples are already in comparative analysis
  ca_dir = normalizePath(
    file.path(
      "..", "..", config$dirs$all$comperative_analysis$topdir))
  dirs_all = normalizePath(
    file.path(ca_dir,
              config$dirs$all$comperative_analysis$draftdirs$full_genome,
              c("Called",
                "Position_Tables")))

  prev_dir = check_if_already_in_ca(metadata = metadata,
                                    dirs = dirs_all,
                                    patterns = config$filename_patterns)
  # Ignoring samples from the current directory that were already added
  x = names(which(sapply(prev_dir, function(x) x == getwd())))
  metadata = metadata[!metadata$ID %in% x, ]
  prev_dir = prev_dir[!names(prev_dir) %in% x]

  # Choosing what to do with files already present from previous runs
  metadata =  already_in_ca_decide(metadata = metadata,
                                   prev_dir = prev_dir,
                                   already_in_ca = config$parameters$already_in_ca)



  # 5. Adding the new sample names to a file with all previous sample names
  sampleidall_file = file.path(ca_dir, config$filenames$all_sample_ids)
  sampleIDall = io_read_table(filename = sampleidall_file,
                              header = FALSE,
                              col.names = names(metadata)[1:2])
  sampleIDall = sampleIDall[!sampleIDall$ID %in% metadata$ID, ]
  sampleIDall = rbind(sampleIDall, metadata[1:2])
  io_write_tsv(df = sampleIDall, filename = sampleidall_file, col.names = F)



  # 6. Adding new samples to the 'Position_Tables' and 'Called' sub-directories,
  # in each draft directory.
  draftdirs = normalizePath(file.path(ca_dir,
                                      config$dirs$all$comperative_analysis$draftdirs))

  add_2_drafts(draftdirs = draftdirs,
               sampleID = metadata,
               snp_pos_pattern = config$filename_patterns$snp_positions,
               import_mode = config$parameters$import_mode,
               subdirs = c(postab_dir = "Position_Tables",
                           called_dir = "Called"))

  logger::log_info("\n")
  return(invisible())
}
