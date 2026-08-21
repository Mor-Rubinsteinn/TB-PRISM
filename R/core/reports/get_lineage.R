get_lineage = function(lineage_file, 
                       ids, 
                       postabfiles, 
                       is_BCG_params) {
  lineage = io_read_table(lineage_file)
  lineage = sort_table(ids = ids, df = lineage, dfname = lineage_file)
  final_lineage = paste(lineage$`Coll lineage (easy)`, 
                        lineage$`Coll lineage_name (easy)`)
  x = lineage$`Homolka species` != "M. tuberculosis" & lineage$`Homolka species` != "unknown" &
    lineage$`Homolka species` != lineage$`Coll lineage_name (easy)`
  if (sum(x))
    final_lineage[x] = paste(final_lineage[x], " (", lineage$`Homolka species`[x], ")", sep = "")
  bovis = grep("bovis", lineage$`Homolka species`)
  # Checking if a bovis strain is BCG
  if (length(bovis)>0) {
    x = sapply(bovis, function(i) {
      id = lineage$SampleID[i]
      logger::log_info("Checking if ", id, " is BCG\n")
      return(is_BCG(id, postabfiles, is_BCG_params))
    })
    if (sum(x) > 0)
      final_lineage[bovis[x]] <- "BCG"
  }
  return(final_lineage)
}



