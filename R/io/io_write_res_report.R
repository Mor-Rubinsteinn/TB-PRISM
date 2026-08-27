io_write_res_report = function(resistance,
                               resistancefile,
                               samplename,
                               druglist,
                               res_catalog,
                               pipeline_dir = "unknown") {
  # Writing to a temp file and keeping a dated backup, via
  # io_write_with_backup() - see that function for why. The un-dated
  # `resistancefile` always ends up holding the most recently generated
  # report.
  write_fn = function(resistancefile) {
    myfile = file(description = resistancefile, open = "w")
    writeLines(paste("Resistance report for", samplename), con = myfile)
    writeLines(paste0("Mutation catalog:\t", res_catalog), con = myfile)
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
  }

  io_write_with_backup(write_fn, resistancefile)
  return(invisible())
}
