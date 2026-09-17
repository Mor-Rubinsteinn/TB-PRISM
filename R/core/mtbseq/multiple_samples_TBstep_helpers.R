TBstep_completed = function(mtbseq_dir,
                            metadata,
                            mtbseq_step, 
                            step_name) {
  
  # Checking if the final output file exists
  file_pattern = stringr::str_replace_all(mtbseq_step$file_pattern, 
                                          pattern = "<[A-Za-z0-9]+>", 
                                          replacement = "[A-Za-z0-9]+")
  preexist = io_list_input_files(file.path(mtbseq_dir, mtbseq_step$dir), 
                                 patterns = file_pattern,
                                 step_name = step_name)
   if (length(preexist) != 1) {
    return(FALSE)
  }
  
  # If a temporal file exists, it means the step was not completed.
  tmp_file_pattern = mtbseq_step$tmp_file_pattern
  if (nchar(tmp_file_pattern) >0) {
    tmp_file_pattern = stringr::str_replace_all(mtbseq_step$tmp_file_pattern, 
                                                pattern = "<[A-Za-z0-9]+>", 
                                                replacement = "[A-Za-z0-9]+")
    tmp_preexist = io_list_input_files(file.path(mtbseq_dir, mtbseq_step$dir), 
                                     patterns = tmp_file_pattern, 
                                     step_name = step_name)
    if (length(tmp_preexist) >0) {
      return(FALSE)
    }
  }
  return(all_id_in_file(filename = preexist, mtbseq_step=mtbseq_step, metadata = metadata))
}


# Get a name of an ouput file of MTBseq, and checks if all samples appear in it
all_id_in_file = function(filename, mtbseq_step, metadata) {
  if (mtbseq_step$TBstep %in% c("TBstats", "TBstrains"))
    return(all_id_in_tbstat_tbstrain(filename, metadata))
  
  if (mtbseq_step$TBstep %in% c("TBjoin", "TBamend"))
    return(all_id_in_tbjoin_tbamend(filename, metadata))
  
  if (mtbseq_step$TBstep == "TBgroups" & mtbseq_step$file_type == "matrix")
    return(all_id_in_matrix(filename, metadata))

  if (mtbseq_step$TBstep == "TBgroups" & mtbseq_step$file_type == "groups") 
    return(all_id_in_groups(filename, metadata))

  return(FALSE)
}

any_empty = function(df) {
  if (any(is.na(df))) return(TRUE)
  return(any(df == ""))
}


all_id_in_tbstat_tbstrain = function(filename, metadata) {
  df = io_read_table(filename)
  id_in_table = lapply(seq_len(nrow(metadata)), function(i) 
    which(df$SampleID == metadata$ID[i] & df$LibraryID == metadata$LibNumber[i]))
  if (any(sapply(id_in_table, length) != 1)) return(FALSE)
  return(!any_empty(df))
}

all_id_in_tbjoin_tbamend = function(filename, metadata) {
  lines = readLines(filename)
  # Line 1 sparsely marks each sample's column block (blank elsewhere),
  # line 2 has the real column labels, data starts at line 3 - not a
  # plain single-header table, so io_read_table() can't be used the way
  # all_id_in_tbstat_tbstrain() uses it.
  if (length(lines) <= 2) return(FALSE)

  header = strsplit(lines[1], split = "\t")[[1]]
  sample_names = header[nzchar(header)][-1]
  id_lib = paste(metadata$ID, metadata$LibNumber, sep = "_")
  if (!all(id_lib %in% sample_names)) return(FALSE)

  # A process killed mid-write can leave a truncated last data line -
  # cheaper than fully parsing this format's ~90+ per-sample columns to
  # check every data row has the same field count as the column-label
  # header (line 2).
  ncol_expected = length(strsplit(lines[2], split = "\t")[[1]])
  ncol_actual = lengths(strsplit(lines[-(1:2)], split = "\t"))
  return(all(ncol_actual == ncol_expected))
}

all_id_in_matrix = function(filename, metadata) {
  x = readLines(filename)
  x = strsplit(x, split = "\t")
  x = x[sapply(x, length) >0]
  ids = sapply(x, "[[", 1)
  ind = sapply(seq_len(nrow(metadata)), function(i)
    which(ids == metadata$ID[i] | 
            ids == paste(metadata$ID[i], metadata$LibNumber[i], sep = "_")))
  if (any(sapply(ind, length) != 1)) return(FALSE)
  snpdist = lapply(x, function(x) as.numeric(x[-1]))
  if (any(sapply(snpdist, function(x) any(is.na(x)))))
    return(FALSE)
  if (any(sapply(snpdist, function(x) any(x <0))))
    return(FALSE)
  return(all(sapply(snpdist, length) == 0:(length(x)-1)))
}

all_id_in_groups = function(filename, metadata) {
  x = readLines(filename)
  i = grep("Output as lists", x, ignore.case = T)
  if (length(i) != 1) return(FALSE)
  id_groups = io_read_table(filename, skip = i, header = FALSE, 
                            col.names = c("id", "group"))
  return(all(metadata$ID %in% id_groups$id))
}


tbstep_missing = function(mtbseq_steps, 
                          mtbseq_dir, 
                          metadata, 
                          step_name) {
  
  mtbseq_steps = mtbseq_steps[mtbseq_steps$TBstep != "TBfull", ]
  multiple_samples = grep("sampleid", mtbseq_steps$file_pattern, ignore.case = T, invert = T)
  complete = sapply(multiple_samples, function(i)
    TBstep_completed(mtbseq_dir = mtbseq_dir, 
                     metadata = metadata,
                     mtbseq_step = mtbseq_steps[i, ], 
                     step_name = step_name))
  if (all(complete)) return(NULL)  
  return(mtbseq_steps$TBstep[multiple_samples[!complete]])
}








