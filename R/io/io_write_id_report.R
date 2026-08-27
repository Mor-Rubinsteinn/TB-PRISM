io_write_id_report = function(metadata,
                              filename,
                              general_info,
                              resistance,
                              clusters
) {
  
  # Helper functions for writing the different report sections
  
  write_line = function(line, filename, append = TRUE) {
    write(x = line, file = filename, append = append)
  }
  
  write_section_headline = function(headline, 
                                    filename,
                                    margins = TRUE, 
                                    ...) {
    if (margins)
      headline  = paste("###" , headline, "###")
    write_line(line = headline, filename, ...)
  }
  
  write_df = function(df, filename) {
    io_write_tsv(df, 
                 filename = filename, 
                 append = TRUE,
                 col.names = FALSE)
  }
  
  write_blank_line = function(filename) {
    write_line(line = "", filename)
  }
  
  write_separator = function(filename) {
    write_line(line = "########################################", 
               filename)
    write_blank_line(filename)
  }
  
  # Writing sample information
  write_section_headline(headline = "Sample Information", 
                         filename, append = FALSE)
  write_df(df = data.frame(title = "Sample name", 
                           content = metadata$ID),
           filename)
  write_separator(filename)
  
  # Writing Sequencing information
  write_section_headline(headline = "Sequencing Information", filename)
  seqdata = metadata[grep("^seq", names(metadata))]
  names(seqdata) = sub("^seq_", "Sequencing ", names(seqdata))
  write_df(df = data.frame(title = names(seqdata), 
                           content = unlist(seqdata)),
           filename)
  write_separator(filename)

  # Writing Analysis information
  write_section_headline(headline = "Analysis Information", filename)
  # write pipeline version
  write_df(df = data.frame(lapply(general_info$pipeline_version, "I")),
           filename)
  # Write version of resistance mutations catalog
  write_df(df = data.frame(title = "Resistance Mutation Catalog", 
                           content = general_info$res_catalog),
           filename)
  # Write date of report 
  write_df(df = data.frame(title = "Report created", 
                           content = format(Sys.time(), "%d-%B-%Y %H:%M:%S %Z")),
           filename)
  write_separator(filename)
  
  # Writing Taxonomy information
  write_section_headline(headline = "Taxonomy", filename)
  taxdata = metadata[grep("taxonomy", names(metadata))]
  taxdata = taxdata[grep("[A-Za-z]", taxdata)]
  names(taxdata) = names(taxdata) |>
    stringr::str_remove(pattern = "taxonomy_") |>
    stringr::str_to_sentence()
  write_df(df = data.frame(title = names(taxdata), 
                           content = unlist(taxdata)),
           filename)
  write_separator(filename)
  
  # Writing reasons for which the sample may have been excluded from further analysis:
  failed = grep("failed", names(metadata), ignore.case = T)
  if (!is.na(failed)  && length(failed) > 0 && nchar(metadata[[failed]]) > 0) {
    write_section_headline(headline = "Concerns for further analysis", filename)
    for (i in failed)
      write_line(line = metadata[[i]], filename)
    write_separator(filename)
  }
  
  # Writing Mapping formation
  write_section_headline(headline = "Mapping to reference genome", filename)
  mapdata = metadata[grep("mapping", names(metadata))]
  if (all(nchar(mapdata) ==0)) {
    write_line("Not done", filename = filename)
  } else {
    names(mapdata) = names(mapdata) |>
      stringr::str_remove(pattern = "mapping_") |>
      stringr::str_to_sentence()
    mapdata = data.frame('Reference genome' = general_info$reference, 
                         mapdata, check.names = F)
    write_df(df = data.frame(title = names(mapdata), 
                             content = unlist(mapdata)),
             filename)
  }
  write_separator(filename)
  
  
  # Writing drug resistance formation
  write_section_headline(headline = "Antimycobacterial drug resistance", filename)
  if (length(resistance) ==0) {
    write_line("Not done", filename = filename)
  } else {
    suppressWarnings(
      io_write_tsv(df = resistance, 
                   filename = filename, 
                   append = TRUE))
  }
  write_separator(filename)
  
  # Writing epidemiology formation
  # Lineage:
  write_section_headline(headline = "Epidemiology", filename)
  lineage = metadata[grep("lineage", names(metadata))]
  if (length(lineage) ==0 || length(lineage[[1]]) == 0 || nchar(gsub(" ", "", lineage)) ==0) {
    write_line("Not done", filename = filename)
    write_blank_line(filename)
  } else {
    names(lineage) = names(lineage) |>
      stringr::str_to_sentence()
    write_df(df = data.frame(title = names(lineage), 
                             content = unlist(lineage)),
             filename)
   
    # Listing samples of the same cluster
    write_blank_line(filename)
    write_section_headline(headline = "Samples belonging to the same Cluster:", 
                           filename, margins = FALSE)
    if (any(is.na(clusters))) {
      write_line("Not done", filename = filename)
    } else {
      if (length(clusters) > 0) {
        clusters = c(metadata$ID, setdiff(clusters, metadata$ID))
        write_df(df = data.frame(clusters), filename)
      } else {
        write_line("Not found", filename = filename)
      }
    }
  }
  write_separator(filename)
  
  write_section_headline(headline = "End of Report", filename)
}