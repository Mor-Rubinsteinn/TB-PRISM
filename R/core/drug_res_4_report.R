drug_res_4_report = function(filename, 
                             drugs, 
                             report_res_mutations) {
  # Read file with resistance results
  resistance = io_read_resistance(filename, 
                                  druglist = c(drugs$first_line, drugs$second_line))
  
  # 1st line drugs:
  res_1stline = resistance[names(resistance) %in% drugs$first_line]
  # If only the summary is required, getting summary for each drug
  if (report_res_mutations$first_line_mutations == "status") {
    df_1stline = data.frame(Drug = unlist(names(res_1stline)), 
                            'Genomic Resistance' = sapply(res_1stline, "[[", "summary"), 
                            check.names = F)
  } else {
    # Getting the resistance relevant mutations, according to the level of details 
    # determined by the parameter report_res_mutations$first_line_mutations
    l = lapply(names(res_1stline), function(drug) {
      # cat(drug, "")
      
      # Get drug summary 
      df = data.frame(Drug = drug, 
                     'Genomic Resistance' = res_1stline[[drug]]$summary,
                     check.names = F)
      # Get mutations
      resmut = reportmut(res_1stline[[drug]]$mutations, 
                         what = report_res_mutations$first_line_mutations)
      # If the number of mutations >1, add blank lines to the drug name and drug 
      # summary columns
      if (nrow(resmut) > 1) {
        df = rbind(df, 
                   data.frame(Drug = rep("", nrow(resmut)-1), 
                              'Genomic Resistance' = rep("", nrow(resmut)-1),
                              check.names = F))
      }
      # Make a drug specific data.frame
      df = cbind(df, resmut)
      # Add lines at the end of the data.frame
      df = add_end_line(df)
      
    })
    # Pile all data.frames one on top of the other
    df_1stline = do.call("rbind", l)
  }
  
  
  # Should 2nd line drug resistance be reported?
  report_2ndline = switch(report_res_mutations$report_2line, 
                          yes = TRUE,
                          no = FALSE, 
                          high_1line = length(
                            grep(
                              "(high probability|conferring)", 
                              df_1stline$`Genomic Resistance`)) >0)
  
  if (report_2ndline) {
    # 2nd line drugs:
    res_2ndline = resistance[names(resistance) %in% drugs$second_line]
    # If only the summary is required, getting summary for each drug
    if (report_res_mutations$second_line_mutations == "status") {
      df_2ndline = data.frame(Drug = unlist(names(res_2ndline)), 
                              'Genomic Resistance' = sapply(res_2ndline, "[[", "summary"), 
                              check.names = F)
    } else {
      # Getting the resistance relevant mutations, according to the level of details 
      # determined by the parameter report_res_mutations$second_line_mutations
      l = lapply(names(res_2ndline), function(drug) {
        # cat(drug, "")
   
        # Get drug summary 
        df = data.frame(Drug = drug, 
                        'Genomic Resistance' = res_2ndline[[drug]]$summary,
                        check.names = F)
        # Get mutations
        resmut = reportmut(res_2ndline[[drug]]$mutations, 
                           what = report_res_mutations$second_line_mutations)
        
        # If the number of mutations >1, add blank lines to the drug name and drug 
        # summary columns
        if (nrow(resmut) > 1) {
          df = rbind(df, 
                     data.frame(Drug = rep("", nrow(resmut)-1), 
                                'Genomic Resistance' = rep("", nrow(resmut)-1),
                                check.names = F))
        }
        # Make a drug specific data.frame
        df = cbind(df, resmut)
        # Add lines at the end of the data.frame
        df = add_end_line(df)
        
      })
      # Pile all data.frames one on top of the other
      df_2ndline = do.call("rbind", l)
    }
    return(rbind(df_1stline, df_2ndline))
  } else {
    return(df_1stline)
  }
}
