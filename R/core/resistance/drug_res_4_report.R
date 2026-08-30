#' Format a group of drugs' resistance results into report table rows
#'
#' Turns a list of per-drug resistance results (as produced by
#' [get_resistance()]) into a flat data.frame ready to be written into a
#' sample report: one row per drug for `report_mode == "status"` (just the
#' genomic-resistance summary), or one row per drug plus one extra row per
#' reported mutation otherwise (via [reportmut()], which also decides which
#' mutations qualify for `report_mode`). When a drug has more than one
#' reported mutation, the `Drug`/`Genomic Resistance` cells are blanked on
#' the extra rows so the drug name isn't repeated. A row of underscores is
#' appended after each drug's block (see [add_end_line()]) as a visual
#' separator.
#'
#' @param reslist Named list of per-drug resistance results (drug -> list
#'   with `$summary` and `$mutations`).
#' @param report_mode One of [reportmut()]'s `what` values (e.g. `"status"`,
#'   `"high"`, `"all"`), controlling which mutations are included per drug.
#' @param resmut_names Column names to keep from each drug's mutation table
#'   and to include (blank-filled if absent) in the final data.frame.
#' @return A data.frame with columns `Drug`, `Genomic Resistance`, and
#'   `resmut_names`, with one or more rows per drug.
#' @noRd
res_4_report  = function(reslist, report_mode, resmut_names) {
  # If only the summary is required, getting summary for each drug
  if (report_mode == "status") {
    final_df = data.frame(Drug = unlist(names(reslist)), 
                            'Genomic Resistance' = sapply(reslist, "[[", "summary"), 
                            check.names = F)
  } else {
    # Getting the resistance relevant mutations, according to the level of details 
    # determined by the parameter report_mode
    l = lapply(names(reslist), function(drug) {
      # Get drug summary
      df = data.frame(Drug = drug, 
                      'Genomic Resistance' = reslist[[drug]]$summary,
                      check.names = F)
      # Get mutations
      resmut = reportmut(reslist[[drug]]$mutations, 
                         what = report_mode)
      # If the number of mutations >1, add blank lines to the drug name and drug 
      # summary columns
      if (is.data.frame(resmut)) {
        resmut = resmut[names(resmut) %in% resmut_names]
        if (nrow(resmut) > 0)
          resmut$Freq = round(as.numeric(resmut$Freq), digits = 2)
        if (nrow(resmut) > 1)
          df = rbind(df, 
                     data.frame(Drug = rep("", nrow(resmut)-1), 
                                'Genomic Resistance' = rep("", nrow(resmut)-1),
                                check.names = F))
        # Make a drug specific data.frame
        df = cbind(df, resmut)
      }
      x = setdiff(resmut_names, names(df))
      if (length(x) > 0)
        df = cbind(df, matrix(data = "", nrow = nrow(df), ncol = length(x), 
                              dimnames = list(NULL, x)))
      df = df[c("Drug", "Genomic Resistance", resmut_names)]
      # Add lines at the end of the data.frame
      
      df = add_end_line(df)
    })
    
    # Pile all data.frames one on top of the other
    final_df = do.call("rbind", l)
  }
  return(final_df)
}


#' Read a sample's resistance report file and format it for the final report
#'
#' Always includes first-line drugs. Second-line drugs are included
#' according to `report_res_mutations$report_2line`: always (`"yes"`),
#' never (`"no"`), or only if at least one first-line drug's genomic
#' resistance summary indicates "high probability" or "conferring"
#' resistance (`"high_1line"`).
#'
#' @param filename Path to the sample's resistance report file (as written
#'   by `io_write_res_report()`).
#' @param drugs Named list with `first_line` and `second_line` elements,
#'   each a named vector/list of drug codes.
#' @param report_res_mutations Config sub-list with `first_line_mutations`,
#'   `second_line_mutations` (both `report_mode` values for [reportmut()])
#'   and `report_2line` (as described above).
#' @return A data.frame of formatted report rows for the included drugs (see
#'   [res_4_report()]).
#' @noRd
drug_res_4_report = function(filename,
                             drugs,
                             report_res_mutations) {
  # Read file with resistance results
  resistance = io_read_resistance(filename, 
                                  druglist = c(drugs$first_line, drugs$second_line))
  
  resmut_names = c("Genomic Position", "Ref", "Alternative allele", 
                   "Gene", "Subst", "Effect", "Freq", "Cov", 
                   "Resistance confidence", "Gene position", 
                   "Codon number", "Product")
  # 1st line drugs:
  df_1stline = res_4_report(reslist = resistance[names(resistance) %in% names(drugs$first_line)], 
                            report_mode = report_res_mutations$first_line_mutations, 
                            resmut_names = resmut_names)
  
  
  # Should 2nd line drug resistance be reported?
  report_2ndline = switch(report_res_mutations$report_2line,
                          yes = TRUE,
                          no = FALSE,
                          high_1line = length(
                            grep(
                              "(high probability|conferring)",
                              df_1stline$`Genomic Resistance`)) >0,
                          stop("Invalid report_2line value: ", report_res_mutations$report_2line))
  
  if (report_2ndline) {
    df_2ndline = res_4_report(reslist = resistance[names(resistance) %in% names(drugs$second_line)], 
                              report_mode = report_res_mutations$second_line_mutations, 
                              resmut_names = resmut_names)
    return(rbind(df_1stline, df_2ndline))
  } else {
    return(df_1stline)
  }
}
