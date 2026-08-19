init_project <- function(run_name, pipeline_dir) {
  config = load_config(pipeline_dir)
  master_dir  = normalizePath(config$master_dir)
  project_dir = file.path(master_dir, "seqruns", run_name)
  
  if (dir.exists(project_dir))
    stop("Project already exists: ", project_dir)
  
  # create the project subdirectory tree
  dirs_to_create = c("FastQC", "Trimmed", "Kraken2",
                     "MTBseq", "Resistance", "Reports")
  for (d in dirs_to_create)
    dir.create(file.path(project_dir, d), recursive = TRUE)
  
  message("Project created: ", project_dir)
  invisible(project_dir)
}