io_write_res_report = function(resistance, 
                               resistancefile, 
                               samplename, 
                               druglist,
                               pipeline_dir = "unknown") {
  myfile = file(description = resistancefile, open = "w")
  writeLines(paste("Resistance report for", samplename), con = myfile)
  writeLines(paste("Mutation catalog:\tWHO-UCN-TB-2023.5"), con = myfile)
  my_run_info = run_info(pipeline_dir = pipeline_dir)
  for (x in my_run_info)
    writeLines(x, con = myfile)
  writeLines("", con = myfile)
  for (drug in names(druglist)) {
    writeLines(text = druglist[[drug]], con = myfile)
    writeLines(text = resistance[[drug]]$summary, con = myfile)
    mut = resistance[[drug]]$mutations
    if (inherits(mut, "data.frame") && nrow(mut) >0)
      suppressWarnings(write.table(mut, file = myfile, append = T, quote = F, 
                                   sep = "\t", row.names = F))
    writeLines(text = "", con = myfile)
  }
  close(myfile)
  return(invisible())
}
