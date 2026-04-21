# Get a name of a sequencing run, according to specified method
get_seqrun = function(runby ="", 
                       filename = NULL) {
  if (length(runby) ==0 || runby == "") 
    runby = "skip"
  
  filerun = switch(runby, 
                   skip = "",
                   origdirname = get_seqrun_from_file(filename), 
                   ask_user = "ask_user")
  if (runby == "ask_user") {
    question = "Please enter sequencing run name"
    filerun = ask.user(question =question, 
                        choices = NULL,
    )
  }
  return(filerun)
}

# Get a date, according to specified method
get_seqdate = function(dateby ="", 
                       filename = NULL) {
  if (length(dateby) ==0 || dateby == "") 
    dateby = "skip"
  
  filedate = switch(dateby, 
                    skip = "",
                    seqfile_date = date_created(filename), 
                    ask_user = "ask_user")
  if (dateby == "ask_user") {
    question = "Please enter sequencing date"
    filedate = ask.user(question =question, 
                        choices = NULL,
                        output_type = "date"
    )
  }
  return(filedate)
}

# Get the creation date of a file
date_created = function(filename) {
  as.Date(file.info(filename)$mtime)
}

# Get a the sequencing platform of a sequencing run
get_seqplatform = function(platformby ="") {
  if (length(platformby) ==0 || platformby == "") 
    platformby = "skip"
  
  filerun = switch(platformby, 
                   skip = "",
                   ask_user = "ask_user")
  if (platformby == "ask_user") {
    question = "Please enter sequencing platform"
    filerun = ask.user(question =question, 
                       choices = NULL,
    )
  }
  return(filerun)
}


# Get the sequencing run name by the directory holding the sequence
get_seqrun_from_file = function(filename) {
  basename(dirname(filename))
}


is_mixture = function(kraken, 
                      cutoffs) {
  for (level in names(cutoffs)) {
    taxon = kraken[grep(paste0("1st ", level, "$"), names(kraken))]
    p = kraken[grep(paste("1st", level, "percent"), names(kraken))]
    if (taxon == names(cutoffs[[level]]))
      if (p < unlist(cutoffs[[level]]))
      return(TRUE)
  }
  return(FALSE)
}

# Getting a table and sorting it by the order of sample names.
# If not all samples are included, print a warning and add empty rows for the 
# missing samples
sort_table = function(ids,
                      df, 
                      dfname = "Table") {
  idcolumn = grep("SampleID", ignore.case = T, names(df))
  if (length(idcolumn) ==0)
    idcolumn = grep("ID", ignore.case = T, names(df))
  if (length(idcolumn) == 0)
    stop("Could not find sample ID column in", dfname)
  idcolumn = idcolumn[1]
  if (!all(ids %in% df[[idcolumn]])) {
    missing = setdiff(ids, df[[idcolumn]])
    warning(paste(
      paste(
        dfname, "missing the following results:"), 
      paste(missing, collapse = "\n"),
      sep = "\n"))
    x = matrix(data = rep("", length(missing)*(ncol(df)-1)), 
               nrow = length(missing), 
               ncol = ncol(df)-1, 
               dimnames = list(NULL, names(df)[-1]))
    newdf = data.frame(SampleID = missing, x, check.names = F)
    df = rbind(df, newdf)
  }
  df = df[order(df[[idcolumn]])[rank(ids)], ]
  return(df)
}

get_taxonomy_info = function(metadata,
                             kraken2file, 
                             mix_cutoff) {
  kraken = io_read_table(kraken2file)
  kraken = sort_table(ids = metadata$ID, df = kraken, dfname = kraken2file)
  toptaxa = kraken[c("1st species", "1st sub-species")]
  names(toptaxa) = gsub("1st ", "", names(toptaxa))
  toptaxa$`sub-species`[grep("^Mycobacterium canettii", toptaxa$`sub-species`)] <- ""
  mixture = apply(kraken, 1, is_mixture, cutoffs = mix_cutoff)
  comment = rep("", nrow(metadata))
  comment[mixture] = "Suspected mixture"
  return(data.frame(toptaxa, comment = comment, check.names = F))
}
                  
get_mapping_info = function(metadata,
                            statfile) {
  mapstat = io_read_table(statfile)
  mapstat = sort_table(ids = metadata$ID, df = mapstat, dfname = statfile)
  mapstat = mapstat[c("(Any) Coverage median", 
                      "% Mapped Reads",
                      "% (Any) Total Bases",
                      "% (Unambiguous) Total Bases")]
  # The original MTBseq output file contains fraction instead of percentage
  mapstat$`% (Any) Total Bases` = paste(100 * mapstat$`% (Any) Total Bases`, "%")
  mapstat$`% (Unambiguous) Total Bases` = paste(100 * mapstat$`% (Unambiguous) Total Bases`, "%")
  
  names(mapstat) = c("Median coverage depth", 
                     "% of reads mapped", 
                     "Any coverage breadth", 
                     "Unambiguous coverage breadth")
  return(mapstat)
}

add_end_line = function(df) {
  df[is.na(df)] <- "NA"
  l = lapply(df, function(x) 
    paste(rep("_", max(nchar(x))), collapse = ""))
  return(rbind(df, l))
}

