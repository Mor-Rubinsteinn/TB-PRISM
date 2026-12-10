#' Build a distance matrix and minimum spanning tree for a chosen group of samples
#'
#' An optional step, not part of the standard [run_pipeline()] sequence.
#' Runs MTBseq's Join, Amend, and Groups steps on a user-chosen group of
#' samples, then writes a pairwise SNP-distance matrix and a minimum
#' spanning tree (in Newick `.nwk` format) built from it.
#'
#' By default the comparison is done on the full genome. For a large group
#' this can take a long time (`config$parameters$mst_runtime_warning_minutes`
#' controls the estimated-runtime threshold above which you'll be asked to
#' confirm); if you decline, this falls back to the same tiered,
#' progressively-narrowing draft-level screening [step_find_clusters()]
#' uses, scoped to just this sample group. In that case the result is no
#' longer a single matrix/tree for the whole group - it's one matrix and
#' one tree per resulting cluster, since samples that don't end up in the
#' same cluster are only known to differ by more than that level's cutoff,
#' not by an exact distance.
#'
#' @param config Named list of pipeline configuration loaded from the YAML
#'   files in `inst/dependencies/` (see [load_config()]).
#' @param sample_ids_file Path to a text file listing the sample IDs to
#'   include, one per line.
#' @param output_dir Directory to write the resulting matrix/tree file(s)
#'   into. Created if it doesn't exist.
#' @param pipeline_dir Path to the root of the tbprism installation.
#' @param project_dir Working directory to return to after this step's
#'   temporary directory changes (it briefly `setwd()`s elsewhere while
#'   running MTBseq's comparative-analysis commands). Defaults to the
#'   current working directory. Not the sequencing-run project directory
#'   used by the standard pipeline steps - this step compares a
#'   user-chosen sample group against the shared comparative-analysis
#'   directory, not any single run.
#'
#' @return Invisibly returns `NULL`.
#' @export
step_build_mst = function(config, sample_ids_file, output_dir, pipeline_dir,
                          project_dir = getwd()) {

  step_name = "Step: Build minimum spanning tree"

  n_cores = get_n_cores(config$parameters$nc)
  io_create_dirs(output_dir)

  ca_dir = normalizePath(file.path(config$dirs$master_dir,
                                   config$dirs$all$comperative_analysis$topdir))
  draft_table = io_read_table(file.path(pipeline_dir, "dependencies", "draft_table.tsv"))
  draft_table$dir = normalizePath(file.path(ca_dir, draft_table$dir))
  mtbseq_steps = io_read_table(file.path(pipeline_dir, "dependencies", "MTBseq_steps.tsv"))

  # Every draft level this step might compare against (including full
  # genome, used unconditionally below) needs its reference genome
  # installed in MTBseq's own var/ref/ first - see io_ensure_mtbseq_ref().
  for (r in draft_table$reference_name)
    io_ensure_mtbseq_ref(r, pipeline_dir = pipeline_dir)

  sample_id = resolve_sample_group(sample_ids_file, ca_dir, config, step_name)
  fg_row = draft_table[draft_table$draft_level == "fullgenome", ]

  # Deciding whether to run the full-genome comparison on the whole group,
  # or fall back to tiered draft-level clustering, based on the estimated
  # runtime for the full-genome option.
  use_drafts = FALSE
  threshold = config$parameters$mst_runtime_warning_minutes
  n = nrow(sample_id)
  est_minutes = estimate_runtime_minutes(n, fg_row)
  if (!is.null(threshold) && est_minutes > threshold) {
    msg = paste0(
      "Comparing all ", n, " samples on the full genome is estimated to take about ",
      round(est_minutes), " minutes, based on runtimes observed for previous ",
      "comparative-analysis runs. Proceed with the full-genome comparison anyway, ",
      "or use faster, tiered draft-level screening instead? Note the draft-level ",
      "option only produces full pairwise distances within the resulting clusters - ",
      "samples that don't end up in the same cluster will not get an exact distance."
    )
    answer = ask_user(msg = msg,
                      options = c("Full genome (slower, exact)", "Draft-level clustering (faster)"),
                      step = step_name, default = "Full genome (slower, exact)")
    use_drafts = answer == "Draft-level clustering (faster)"
  }

  if (!use_drafts) {
    project_name = paste("mst", Sys.Date(), sep = "_") 
    while (file.exists())
    
    
    
    write_mst_outputs(sample_id = sample_id, draft_row = fg_row,
                      mtbseq_steps = mtbseq_steps, output_dir = output_dir,
                      project_name = set_project_name(draft_dir = fg_row$dir), 
                      suffix = "", n_cores = n_cores, project_dir = project_dir)
    return(invisible())
  }

  clusters = find_clusters_within_group(sample_id, draft_table, mtbseq_steps,
                                        config, project_dir, n_cores)
  clusters = clusters[sapply(clusters, length) > 1]
  if (length(clusters) == 0) {
    logger::log_info("No cluster with more than one sample was found - nothing to build a tree from.\n")
    return(invisible())
  }

  for (g in names(clusters)) {
    this_sample_id = sample_id[sample_id$id %in% clusters[[g]], ]
    logger::log_info("Cluster ", g, " (", nrow(this_sample_id), " samples): ",
                     paste(this_sample_id$id, collapse = ", "))
    write_mst_outputs(sample_id = this_sample_id, draft_row = fg_row,
                      mtbseq_steps = mtbseq_steps, output_dir = output_dir,
                      project_name = paste(set_project_name(draft_dir = fg_row$dir), g, sep = "_"), 
                      suffix = paste0("_", g),
                      n_cores = n_cores, project_dir = project_dir)
  }
  invisible(NULL)
}


set_project_name = function(draft_dir) {
  project_name = paste("mst", Sys.Date(), sep = "_")
  l = list.files(draft_dir, pattern = paste(project_name, "sampleid", sep = "_"))
  while (length(l) > 0)
    project_name = paste("mst", format(Sys.time(), "%Y-%m-%d_%H%M%S"), sep = "_")
  good = c(Joint = FALSE, Amend = FALSE, Groups = FALSE)
  while(any(!good)) {
    project_name = paste("mst", format(Sys.time(), "%Y-%m-%d_%H%M%S"), sep = "_")
    for (mydir in file.path(draft_dir, names(good))) {
      l = list.files(mydir, pattern = paste0(project_name, "_joint_cf"))
      good[basename(mydir)] = (length(l) == 0)
    }
  }
  return(project_name)
}


# Computes one distance matrix + Newick tree for one group of samples and
# writes both to output_dir.
write_mst_outputs = function(sample_id, draft_row, mtbseq_steps, output_dir,
                             project_name, suffix, n_cores, project_dir) {
  mat = get_dist_matrix(sample_id = sample_id,
                        draftdir = draft_row$dir,
                        ref = draft_row$reference_name,
                        project_name = project_name(draft_row$dir),
                        window = draft_row$window,
                        maxdist = draft_row$maxdist,
                        output_steps = mtbseq_steps[mtbseq_steps$comperative_analysis == "output", ],
                        n_cores = n_cores,
                        project_dir = project_dir)

  matfile = file.path(output_dir, paste0("mst_distance_matrix", suffix, ".tsv"))
  nwkfile = file.path(output_dir, paste0("mst", suffix, ".nwk"))
  io_write_distmatrix(mat, matfile)
  build_mst_newick(mat, nwkfile)
  logger::log_info("Wrote ", matfile, " and ", nwkfile)
}
