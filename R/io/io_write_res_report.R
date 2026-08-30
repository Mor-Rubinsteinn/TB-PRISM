#' Write a single sample's drug-resistance report as a plain-text file
#'
#' Writes a header (sample name, mutation catalog version, and pipeline run
#' info from [run_info()]) followed by one block per drug in `druglist`:
#' the drug's display name, its resistance summary text, and (if present) a
#' tab-separated table of its supporting mutations. Written via
#' [io_write_with_backup()] (writing to a temp file first and keeping a
#' dated backup copy - see that function for why), so `resistancefile`
#' always ends up holding the most recently generated report.
#'
#' @param resistance The sample's resistance result: a named list by drug,
#'   each element a list with `$summary` (text) and `$mutations` (a
#'   mutation data frame, or `NULL`).
#' @param resistancefile Path to write the report to.
#' @param samplename Sample identifier, used in the report header.
#' @param druglist Named list mapping each drug's short code to its full
#'   display name; determines both the section order and which drugs are
#'   written.
#' @param res_catalog Identifier/version of the resistance mutation catalog
#'   used, written into the header.
#' @param pipeline_dir Path to the pipeline installation, passed to
#'   [run_info()] to record pipeline version/provenance in the header
#'   (default `"unknown"`).
#' @return `NULL`, invisibly.
#' @noRd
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
