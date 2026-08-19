io_run_mtbseq = function(TBstep = "TBfull", 
                         sampleidfile = NULL,
                         continue = TRUE,
                         ref = NULL,
                         n_cores = 1,
                         env = "bioconda",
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
  cmd = "MTBseq"
  args = c("--step ", TBstep)
  
  if (length(sampleidfile) >0)
    args = c(args, "--samples", sampleidfile)
  
  if (continue) 
    args = c(args, "--continue")
  
  if (length(ref) >0) 
    args = c(args, "--ref", ref)
  
  if (length(n_cores) >0 && n_cores >1)
    args = c(args, "--threads", n_cores)
  
  if (length(project_name) >0) 
    args = c(args, "--project", project_name)
  
  if (length(window) >0 && !is.na(window))
    args = c(args, "--window", window)
  
  if (length(distance))
    args = c(args, "--distance", distance)
  

  if (length(mincovf) >0) args = c(args, "--mincovf", mincovf)
  
  if (length(mincovr) >0) args = c(args, "--mincovr", mincovr)
  
  if (length(minphred) >0) args = c(args, "--minphred", minphred)
  
  if (length(minfreq) >0) args = c(args, "--minfreq", minfreq)
  
  if (length(unambig) >0) args = c(args, "--unambig", unambig)
  
  if (length(quiet) >0) args = c(args, "--quiet", quiet)
  
  if (length(help) >0) args = c(args, "--help", help)
  
  if (length(version) >0) args = c(args, "--version", version)

  if (length(check) >0) args = c(args, "--check", check)
  
  logger::log_info(paste0("\n", paste(c(cmd, args), collapse = " "), "\n"))
  
  
  if (!is.null(env)) {
    res <- system2("conda", c("run", "-n", shQuote(env), cmd, args), 
                   stdout = TRUE, stderr = TRUE)
  } else {
    res <- system2(cmd, args, stdout = TRUE)
  }
  
  # finish_line = grep("### MTBseq finished!!! ###", res)
  # if (!(length(res) %in% finish_line)) {
  
  status <- attr(res, "status")
  if (length(status) == 0) status = 0
  if (status !=0) {
    log_warn(output)
    log_abort(step_name = "MTBseq", 
              msg = 
                "\n### Could not run", 
              paste(c("run", "-n", shQuote(env), cmd, args), collapse = " "), 
              ". Did you remember to activate the conda environment? ###\n")
  }
  
  return(paste(c(cmd, args), collapse = " "))
}
