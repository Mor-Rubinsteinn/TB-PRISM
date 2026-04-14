io_run_mtbseq = function(TBstep = "TBfull", 
                         sampleidfile,
                         continue = TRUE,
                         ref = NULL,
                         n_cores = 1,
                         env = NULL,
                         project_name = NULL, 
                         window = NULL, 
                         distance = NULL, 
                         mincovf = NULL, 
                         mincovr = NULL, 
                         minphred = NULL, 
                         minfreq = NULL, 
                         unambig = NULL, 
                         quiet = NULL, 
                         help = NULL, 
                         version = NULL, 
                         check = NULL
) {
    cmd = paste("MTBseq --step ", TBstep)
  if (length(sampleidfile) >0)
  cmd = paste(cmd, " --samples", sampleidfile)
  if (continue) 
    cmd = paste(cmd, "--continue")
  
  if (length(ref) >0) 
    cmd = paste(cmd, "--ref", ref)
  
  if (length(n_cores) >0 && n_cores >1)
      cmd = paste(cmd, "--threads", n_cores)
  
  if (length(project_name) >0) 
    cmd = paste(cmd, "--project", project_name)
  
  if (length(window) >0 )
    cmd = paste(cmd, "--window", window)
  
  if (length(distance))
    cmd = paste(cmd, "--distance", maxdist)
  

  if (length(mincovf) >0) cmd = paste(cmd, "--mincovf", mincovf)
  
  if (length(mincovr) >0) cmd = paste(cmd, "--mincovr", mincovr)
  
  if (length(minphred) >0) cmd = paste(cmd, "--minphred", minphred)
  
  if (length(minfreq) >0) cmd = paste(cmd, "--minfreq", minfreq)
  
  if (length(unambig) >0) cmd = paste(cmd, "--unambig", unambig)
  
  if (length(quiet) >0) cmd = paste(cmd, "--quiet", quiet)
  
  if (length(help) >0) cmd = paste(cmd, "--help", help)
  
  if (length(version) >0) cmd = paste(cmd, "--version", version)

  if (length(check) >0) cmd = paste(cmd, "--check", check)
  
  cat("\n", cmd, "\n")
  
  if (!is.null(env))
    system(paste("conda activate", env))
  
  x = 
  
  x = try(system(cmd), silent = T)
  if (class(x) == "try-error") {
    stop("\n### Could not run MTBseq. Did you remember to activate bioconda? ###\n")
  }
  if (!is.null(env))
    system("conda deactivate")
  
  return(cmd)
}
