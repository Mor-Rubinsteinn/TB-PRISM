# Checking which MTBseq output files already exists, and finding which
# TBstep was not run yet for each sample. The functions in this file only apply
# to steps which produce separate output file/s for each sample.

# For each sample, checking which steps were completed, out of all steps
# which produce separate output files for each sample.
# It is possible that all steps were completed, and then files from earlier
# steps were deleted. If TBlist and TBvaraiants steps were already completed,
# and their output files are present, there is no need to re-run earlier steps.
# TODO: not yet handled here - the resistance step reads GATK_Bam/*.gatk.bam
# directly, so if that file gets deleted (e.g. by step_delete_temp_dirs())
# before resistance analysis has actually consumed it, this function has no
# way to know and would still report the sample as fully done. Detecting
# that would mean passing resistance-completion status into this function,
# which it doesn't currently receive.
get_sample_tbstep = function(id,
                         lib,
                         mtbseq_steps,
                         mtbseq_dir) {
  ca_input = which(mtbseq_steps$comperative_analysis == "input")
  complete = sapply(ca_input, function(i)
    id_TBstep_completed(mtbseq_dir = mtbseq_dir, id = id, lib = lib,
                        mtbseq_step = mtbseq_steps[i, ]))
  if (all(complete)) return(NULL)
  if (any(complete)) return(mtbseq_steps$TBstep[ca_input[!complete][1]])

  pre_ca = setdiff(grep("sampleid", mtbseq_steps$file_pattern), ca_input)
  complete = sapply(pre_ca, function(i)
    id_TBstep_completed(mtbseq_dir = mtbseq_dir, id = id, lib = lib,
                        mtbseq_step = mtbseq_steps[i, ]))
  if (all(complete)) return(mtbseq_steps$TBstep[ca_input][1])
  return(mtbseq_steps$TBstep[pre_ca[!complete][1]])
}

get_step_per_sample = function(metadata,
                    mtbseq_steps,
                    mtbseq_dir) {
   sample_tbsteps = lapply(seq_len(nrow(metadata)), function(i)
     get_sample_tbstep(id = metadata$ID[i], lib = metadata$LibNumber[i],
                       mtbseq_steps = mtbseq_steps, mtbseq_dir = mtbseq_dir))
   if (all(sapply(sample_tbsteps, length)==0)) return(NULL)
   return(data.frame(ID = metadata$ID[sapply(sample_tbsteps, length)>0],
                     LibNumber = metadata$LibNumber[sapply(sample_tbsteps, length)>0],
                     TBstep = unlist(sample_tbsteps)))
}

# Cleaning files of unfinished steps from output directories
clean_unfinished_TBstep = function(single_sample_step,
                                   mtbseq_steps,
                                   mtbseq_dir,
                                   step_name) {
  for (i in seq_len(nrow(single_sample_step))) {
    id = single_sample_step$ID[i]
    lib = single_sample_step$LibNumber[i]
    if (!single_sample_step$TBstep[i] %in% mtbseq_steps$TBstep) {
      logger::log_warn(paste("Found no TBstep", single_sample_step$TBstep[i],
                             "in MTBseq"))
      next
    }
    j = min(which(mtbseq_steps$TBstep == single_sample_step$TBstep[i]))
    while (j <= nrow(mtbseq_steps)) {
      files_to_delete = io_list_input_files(file.path(mtbseq_dir, mtbseq_steps$dir[j]),
                                            patterns = id, step_name = step_name)
      if (length(files_to_delete) > 0){
        io_file_remove(files_to_delete)
      }
      j = j+1
    }
  }
}

# Checking if there are missing genomic positions in MTBseq output files that have one
# row for every reference genome position.
missing_pos = function(filename, min_last_pos = 4411500, pos_column = 2, sep = "\t") {
  if (!file.exists(filename)) return(TRUE)
  x = io_run_external(cmd = "tail", args = c("-1", shQuote(filename)), verbose = FALSE)
  last_pos = strsplit(x$output, split = sep)[[1]][pos_column]
  last_pos = as.numeric(last_pos)
  return(last_pos < min_last_pos)
}

# For a sample id, check if a certain TBstep (MTBseq step) was completed.
id_TBstep_completed = function(mtbseq_dir,
                               id,
                               lib,
                               mtbseq_step) {

  # Checking if the final output file exists
  file_pattern = mtbseq_step$file_pattern |>
    stringr::str_replace_all("<sampleid>", id) |>
    stringr::str_replace_all("<lib>", lib)
  preexist = io_check_preexist(dir = file.path(mtbseq_dir, mtbseq_step$dir),
                               sampleids = id,
                               filename_pattern = file_pattern)
  if (!(id %in% preexist)) {
    return(FALSE)
  }

  # If a temporal file exists, it means the step was not completed.
  tmp_file_pattern = mtbseq_step$tmp_file_pattern
  if (nchar(tmp_file_pattern) >0) {
    tmp_file_pattern = tmp_file_pattern |>
      stringr::str_replace_all("<sampleid>", id) |>
      stringr::str_replace_all("<lib>", lib)
    tmp_preexist = io_check_preexist(dir = file.path(mtbseq_dir, mtbseq_step$dir),
                                     sampleids = id,
                                     filename_pattern = tmp_file_pattern)
    if (id %in% tmp_preexist) {
      return(FALSE)
    }
  }

  if (mtbseq_step$TBstep  == "TBpile") {
    f = io_list_input_files(file.path(mtbseq_dir, mtbseq_step$dir),
                            patterns = file_pattern)
    return(!missing_pos(f, pos_column = 2))
  }

  if (mtbseq_step$TBstep  == "TBlist") {
    f = io_list_input_files(file.path(mtbseq_dir, mtbseq_step$dir),
                            patterns = file_pattern)
    return(!missing_pos(f, pos_column = 1))
  }
  return(TRUE)
}
