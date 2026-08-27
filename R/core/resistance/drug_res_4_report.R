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
