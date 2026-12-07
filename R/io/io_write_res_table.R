#' Write a single sample's drug-resistance result as one flat table
#'
#' The same result as [io_write_res_report()], laid out for programs and
#' spreadsheets rather than for reading: one table, one row per mutation,
#' with the drug and the drug's resistance prediction repeated on every row.
#' A drug with no mutations to list still gets one row, with the mutation
#' columns empty, so every drug in `druglist` appears. Run information
#' (sample, catalog version, pipeline version) is written above the table
#' on lines starting with `#`, which most readers skip as comments (e.g.
#' `read.delim(f, comment.char = "#")`, `pandas.read_csv(f, sep = "\t",
#' comment = "#")`).
#'
#' Written via [io_write_with_backup()], like the report.
#'
#' @inheritParams io_write_res_report
#' @param tablefile Path to write the table to.
#' @return `NULL`, invisibly.
#' @noRd
io_write_res_table = function(resistance,
                              tablefile,
                              samplename,
                              druglist,
                              res_catalog,
                              pipeline_dir = "unknown") {
  rows = lapply(names(druglist), function(drug) {
    prediction = resistance[[drug]]$summary
    if (length(prediction) == 0) prediction = NA_character_
    # The summary is one line of text; keep it to one cell.
    prediction = gsub("[\t\r\n]+", " ", paste(prediction, collapse = " "))
    mut = resistance[[drug]]$mutations
    if (!inherits(mut, "data.frame") || nrow(mut) == 0)
      mut = data.frame(row.names = 1)
    data.frame(Sample = samplename, Drug = druglist[[drug]],
               Prediction = prediction, mut,
               check.names = FALSE, stringsAsFactors = FALSE)
  })
  # The same columns in every table, even a sample with no mutations at
  # all, so tables of different samples can be stacked. Any column the
  # mutation tables gain later is kept, after these.
  cols = unique(c("Sample", "Drug", "Prediction", res_table_mutation_columns(),
                  unlist(lapply(rows, names))))
  rows = lapply(rows, function(r) {
    r[setdiff(cols, names(r))] = NA
    r[cols]
  })
  table = do.call(rbind, rows)

  write_fn = function(tablefile) {
    con = file(description = tablefile, open = "w")
    on.exit(close(con))
    header = c(paste("Resistance table for", samplename),
               paste("Mutation catalog:", res_catalog),
               run_info(pipeline_dir = pipeline_dir))
    writeLines(paste("#", header), con = con)
    suppressWarnings(write.table(table, file = con, quote = FALSE, sep = "\t",
                                 row.names = FALSE, na = ""))
  }

  io_write_with_backup(write_fn, tablefile)
  invisible()
}

# The mutation columns of the resistance report (summarize_sample_resistance()).
res_table_mutation_columns = function() {
  c("Genomic Position", "Ref", "Alternative allele", "Gene", "Subst", "Effect",
    "Freq", "Cov", "Resistance confidence", "Gene position", "Codon number",
    "Product")
}
