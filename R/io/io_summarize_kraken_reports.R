io_summarize_kraken_reports = function(metadata, top_taxa) {
  reports = lapply(metadata$kraken_report_file, scan, what = "", sep="\n", quiet = T)
  top_taxa_list  = lapply(reports, get_top_taxa, config=top_taxa)
  return(data.frame(SampleID = metadata$ID, 
                    do.call("rbind", top_taxa_list), check.names = F))                        
  
}
