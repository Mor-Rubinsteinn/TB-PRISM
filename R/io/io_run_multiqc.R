io_run_multiqc = function(dir, env) {
  cmd = paste0("multiqc -o ", dir, "/ ", dir, "/")
  if (!is.null(env))
  system(paste("conda activate", config$conda_env$multiqc))
  system(cmd)
  if (!is.null(env))
  system("conda deactivate")
}