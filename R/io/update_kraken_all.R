#### Update a table of all kraken2 runs, including previous sequencing runs

# Input:
#   1. kraken_summary_all_file: a file with all previous kraken results, 
#   2. kraken_summary_file: the file with the new kraken results 
#   3. mode: what to do if one of the samples was already analyzed previously, 
#      and the new results are different than the previos ones. takes one of the 
#      following valies:
#       'replace' : replace old results with new one
#       'skip' : keep old results and ignore the new ones
#       'interactive' : ask the user to choose.
#   4. diff_cutoff: The maximum difference in percantages of the same annotation 
#                   to consider as the (almost) same.
#   5. min_annot_cutoff: If the difference in percantages of the same annotation 
#     is higher than diff_cutoff, but the annotation for this level is lower than 
#     this value in both tables,the results will be considered as (almost) the same.
#   6. pipeline_root: were this pipeline is installed

update_kraken_all = function(kraken_summary_all_file, kraken_summary_file, mode, 
                             diff_cutoff, min_annot_cutoff, pipeline_root) {
  logger::log_info("Reading new kraken2 results from {kraken_summary_file}")
  new_kraken = read.delim(kraken_summary_file, check.names = F)
  kraken_summary_file = normalizePath(kraken_summary_file)
  new_kraken$dir = gsub(basename(kraken_summary_file), "", kraken_summary_file)
  logger::log_info("Reading a table of all previous kraken2 results from {kraken_summary_all_file}")
  all_kraken = read.delim(kraken_summary_all_file, check.names = F)
  logger::log_info("Comparing new kraken2 results with previous kraken2 results")
  source(file.path(pipeline_root, "R", "core", "helper_functions", "fastq_helpers.R"))
  differences = compare_kraken_summary(all_kraken, new_kraken, diff_cutoff, min_annot_cutoff)
  if (length(differences) == 0) {
    all_kraken = rbind(all_kraken, new_kraken)
  } else {
    if (length(grep("Different column names", differences, ignore.case = T))) {
      a = gsub("(D|d)ifferent column names:* *", "", differences)
      msg = paste("Column names", a, "appear in", kraken_summary_file, "but not in", 
                  kraken_summary_all_file, sep = "\n")
      logger::log_error(msg)
      stop(msg)
    } else {
      for (msg in differences) {
        logger::log_info(msg)
        logger::log_info("")
      }
      all_kraken = switch(mode
            "replace" = {
              source(file.path(pipeline_root, "R", "core", "helper_functions", "add_and_replace_in_table.R"))
              return(add_and_replace_in_table(all_kraken, new_kraken, by="SampleID"))
            }, 
            "skip" = {
              rbind(all_kraken, 
                    new_kraken[!new_kraken$SampleID] %in% all_kraken$SampleID,])
            },
            "interactive" = {
              source(file.path(pipeline_root, "R", "core", "ui", "ui_kraken_update.R"))
              ui_kraken_update(all_kraken, new_kraken, differences)
            },
            stop(paste("Invalid mode", mode))
      )
    }
  }
  logger::log_info("Updating the file with previous kraken2 results in {kraken_summary_all_file}")
  write.table(all_kraken, file = kraken_summary_all_file, append = F, quote = F, 
              sep = "\t", row.names = F)
}
