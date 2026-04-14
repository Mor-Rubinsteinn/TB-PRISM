# Parsing the names of a list of fastq files and getting the sample IDs.
# returning a data.frame with the columns ID and LibNumber, containing the
# sample IDs and the library number from the sequencing run.

parse_fastq_filenames <- function(filenames, 
                                  patterns) {
  
  parsed_list <- lapply(basename(filenames), function(myfile) {
    
    for (pattern in patterns) {
      m <- regexec(pattern, myfile)
      res <- regmatches(myfile, m)[[1]]
      
      if (length(res) > 0) {
        
        # Extract ID and Read safely depending on pattern
        id <- res[2]
        
        l = gregexec("\\(\\[A-Za-z0-9\\]\\+\\)", pattern)[[1]]
        lib = if (length(l)>1) {
          res[3]
        } else {
          ""
        }
        
        read_val <- if (grepl("R[12]", myfile)) {
          sub("R", "", res[grep("^R?[12]$", res)])
        } else if (grepl("[12]P", myfile)) {
          sub("P", "", res[grep("^[12]P$", res)])
        } else {
          res[grep("^[12]$", res)]
        }
        
        return(list(
          file = myfile,
          ID = id,
          LibNumber = lib,
          Read = read_val
        ))
        
      }
    }
    
    stop("Filename does not match any allowed pattern: ", myfile)
  })
  
  fq_info <- do.call(rbind, lapply(parsed_list, as.data.frame))
  fq_info$file_full <- filenames
  
  rownames(fq_info) <- NULL
  
  # Ensure exactly one R1 and one R2 per ID
  check_pair(fq_info)

  return(fq_info)
}

# Getting a data.frame with file names and their samples and pair and 
# making sure each sample has exactly one R1 file and one R2 file
check_pair = function(fq_info) {
  pair_table = table(fq_info$ID, fq_info$Read)
  x = lapply(1:2, function(read) {
    if (any(pair_table[, read] ==0)) {
      stop(paste("Missing R1 file for", 
                 paste(names(which(pair_table[, read] ==0)), collapse = ", ")))
    }
    if (any(pair_table[, read] > 1)) {
      stop(paste("More than one R1 file for", 
                 paste(names(which(pair_table[, read] > 1)), collapse = ", ")))
    }
  })  
}

fastq_uniformat = function(filenames, 
                           patterns) {
  fq_info = parse_fastq_filenames(filenames, patterns$fastq_patterns)
  new_filenames = sapply(seq_len(nrow(fq_info)), function(i) {
    # cat(i, "")
    if (fq_info$Read[i] == 1) {
      return(
        patterns$r1_uniform_pattern |>
          stringr::str_replace("ID", fq_info$ID[i]) |>
          stringr::str_replace("LibNumber", fq_info$LibNumber[i])
        # sub("ID", fq_info$ID[i], 
        #     sub("LibNumber", fq_info$LibNumber[i], 
        #         patterns$r1_uniform_pattern))
      )
    } else {
      return(
        patterns$r1_uniform_pattern |>
          stringr::str_replace("1", "2") |>
          stringr::str_replace("ID", fq_info$ID[i]) |>
          stringr::str_replace("LibNumber", fq_info$LibNumber[i])
        # sub("ID", fq_info$ID[i], 
        #     sub("LibNumber", fq_info$LibNumber[i], 
        #         sub("1", "2", 
        #             patterns$r1_uniform_pattern)))
      )
    }
  })
}

get_sample_info = function(filenames, patterns) {
  fq_info = parse_fastq_filenames(filenames, patterns)
  sample_info = tidyr::pivot_wider(
    fq_info, 
    id_cols = "ID", 
    names_from = "Read",
    values_from = c("LibNumber", "file_full")
  )
  sample_info = sample_info[names(sample_info) != "LibNumber_2"]
  names(sample_info) = c("ID", "LibNumber", "R1_original_path", "R2_original_path")
  sample_info
}
