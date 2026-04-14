io_run_mtbseq = function(sampleidfile,
                         env = NULL,
                         nc = NULL, 
                         TBstep = "TBfull", 
                         project_name = NULL) {
  cmd = paste("MTBseq --step ", TBstep, " --samples", sampleidfile)
  threads = get_n_cores(mode = nc)
  if (length(threads) >0 && threads >1)
    cmd = paste(cmd, "--threads", threads)
  if (!is.null(env))
    system(paste("conda activate", env))
  system(cmd)
  if (!is.null(env))
    system("conda deactivate")
  
}