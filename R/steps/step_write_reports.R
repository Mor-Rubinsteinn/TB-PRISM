#' Write per-sample summary reports
#'
#' Assembles a tab-delimited report for each sample combining sequencing
#' metadata (run name, date, platform), taxonomy (Kraken2), mapping statistics
#' (H37Rv coverage), lineage, drug resistance predictions, and transmission
#' cluster membership. Reports are written to the project `Reports/` directory.
#' If a report for a sample already exists, the filename is timestamped to
#' avoid overwriting.
#'
#' @param config Named list of pipeline configuration loaded from the YAML
#'   files in `inst/dependencies/` (see [load_config()]).
#' @param pipeline_dir Path to the root of the tbprism package / pipeline
#'   installation, used to retrieve version information.
#' @param project_dir Path to this sequencing run's project directory.
#'
#' @return Invisibly returns the metadata `data.frame` with all assembled
#'   report fields.
#' @export
step_write_reports = function(config,
                              pipeline_dir, 
                              project_dir) {

  step_name = "Step: Write reports"

  # 1. Get pipeline inforamtion
  runinfo = run_info(pipeline_dir)
  res_catalog = config$resistance$res_catalog


  # 2. Get sample names
  metadatafile = file.path(project_dir,
                           config$filenames$metadata)
  metadata = io_read_table(filename = metadatafile)


  # 3. Create results directory
  report_dir = file.path(project_dir,
                         config$dirs$this_project$report)
  io_create_dirs(report_dir)
  # Pattern for report file name
  outputname = config$filename_patterns$report


  # 4. Getting sequencing information
  metadata$seq_run = get_seqrun(runby = config$parameters$seqrun,
                        filename = metadata$R1_original_path)
  # We take the date of the creation of the sequence files
  metadata$seq_date = get_seqdate(dateby = config$parameters$seqdate,
                         filename = metadata$R1_original_path)
  metadata$seq_date = as.character(metadata$seq_date)
  metadata$seq_platform = get_seqplatform(platformby = config$parameters$seqplatform)


  # 5. Get Taxonomy information
  taxonomy = get_taxonomy_info(metadata,
                             kraken2file =
                               normalizePath(
                                 file.path(project_dir,
                                         config$dirs$this_project$read_taxonomy_dir,
                                         config$filenames$kraken_summary$summary_file)),
                             mix_cutoff = config$parameters$cutoffs$mtbseq$kraken
  )
  names(taxonomy) = paste("taxonomy", names(taxonomy), sep = "_")
  taxonomy$`taxonomy_sub-species`[taxonomy$taxonomy_species == "Mycobacterium tuberculosis"] = ""
  metadata = cbind(metadata, taxonomy)


  # 6. Get information about mapping to H37rv genome
  mapping = get_mapping_info(metadata,
                             statfile =
                               normalizePath(
                                 file.path(project_dir,
                                           config$dirs$this_project$mtbseq_dir,
                                           config$dirs$mtbseq$statistics,
                                           config$filenames$mtbseq_statistics))
  )
  names(mapping) = paste("mapping", names(mapping), sep= "_")
  metadata = cbind(metadata, mapping)


  # 7. Get resistance information
  res_dir =  normalizePath(file.path(project_dir,
                                     config$dirs$this_project$resistance))

  resistance = lapply(metadata$ID, function(id) {
    f =  config$filenames$resistance
    f = gsub("ID", id, f)
    f = suppressWarnings(
      normalizePath(
        file.path(res_dir, f)))
    if (!file.exists(f)) return(NULL)
    drug_res_4_report(filename = f,
                      drugs = config$drugs,
                      report_res_mutations = config$parameters$report_res_mutations)
  })
  names(resistance) = metadata$ID
  
  # 8. Get epidemiology information
  # 8.1 Lineage of each sample
  mtbseqdir = normalizePath(file.path(
    project_dir,
    config$dirs$this_project$mtbseq_dir))
  lineagefile = normalizePath(file.path(
    mtbseqdir,
    "Classification",
    config$filenames$lineage))

  postabdir = normalizePath(file.path(
    mtbseqdir,
    "Position_Tables"))
  postabfiles = io_list_input_files(postabdir, patterns = config$filename_patterns$pos_tab)

  metadata$lineage = get_lineage(lineagefile,
                        ids = metadata$ID,
                        postabfiles = postabfiles,
                        is_BCG_params = config$parameters$is_BCG)


  # 8.2 Clusters
  groupfile = normalizePath(file.path(
    project_dir,
    "Clusters",
    config$filenames$cluster_file
  ))
  clustering = file.exists(groupfile)
  if (clustering) {
    groups = io_read_table(groupfile)
    clusters = lapply(metadata$ID, function(id) {
      groups$id[groups$group %in% groups$group[groups$id == id]]
    })
    names(clusters) = metadata$ID
    # Every sample sharing the "ungrouped" sentinel group would otherwise
    # match every OTHER ungrouped sample too (they all literally share that
    # one group value), wrongly showing up as if they clustered together -
    # give each of them an empty cluster instead. character(0), not a
    # string, to match io_write_id_report()'s documented contract for
    # `clusters` ("empty if the sample wasn't assigned to any cluster") and
    # let its own existing "Not found" fallback handle the message.
    for (id in intersect(groups$id[groups$group == "ungrouped"], metadata$ID))
      clusters[[id]] = character(0)

  } else {
    clusters = lapply(metadata$ID, function(id) NA)
  }

  # 9. General inforamtion
  # Reference genome:
  reffile = normalizePath(
    file.path(config$dirs$master_dir, config$filenames$ref_genome))
  if (file.exists(reffile)) {
    reference = scan(reffile, what = "", n = 1, sep = "\n")
    reference = sub("^>", "", reference)
  } else
    reference = "M. tuberculosis_H37Rv NC_000962.3"
  general_info = list(pipeline_version = runinfo,
                      runinfo = runinfo,
                      res_catalog = res_catalog,
                      reference = reference)
  
  


  # 10. Write a report for each sample
  for (i in seq_len(nrow(metadata))) {
    f = outputname |>
      stringr::str_replace("<sampleid>", metadata$ID[i]) |>
      stringr::str_replace("<date>", as.character(Sys.Date()))
    x = io_list_input_files(report_dir, f)
    if (length(x) > 0) {
      x = format(Sys.time(), "%Y-%m-%d_%H-%M-%S")
      f = outputname |>
        stringr::str_replace("<sampleid>", metadata$ID[i]) |>
        stringr::str_replace("<date>", x)
    }
    io_write_id_report(metadata = metadata[i,],
                       filename = file.path(report_dir, f),
                       general_info = general_info,
                       resistance = resistance[[i]],
                       clusters = clusters[[i]]
    )

  }


  logger::log_info("\n")
  invisible(metadata)
}
