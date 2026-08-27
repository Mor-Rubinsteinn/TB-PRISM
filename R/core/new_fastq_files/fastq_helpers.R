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

        # Capture group 2 (res[3]) is a library number only if it isn't
        # itself the read marker - patterns without a separate lib field
        # (nolibnum, sra) have the read marker directly in group 2, while
        # patterns with a lib field (short, long, trimmomatic) have the
        # read marker one group later, in group 3. Checking what group 2
        # actually matched (rather than comparing the ID and lib capture
        # groups' regex text for equality) doesn't depend on those two
        # groups happening to be spelled identically in filename_patterns.yml.
        is_read_marker = function(x) grepl("^(R?[12]|[12]P)$", x)
        lib = if (length(res) > 2 && !is_read_marker(res[3])) res[3] else ""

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
      stop(paste(paste0("Missing R", read, " file for"),
                 paste(names(which(pair_table[, read] ==0)), collapse = ", ")))
    }
    if (any(pair_table[, read] > 1)) {
      stop(paste(paste0("More than one R", read, " file for"),
                 paste(names(which(pair_table[, read] > 1)), collapse = ", ")))
    }
  })
}

fastq_uniformat = function(filenames, 
                           patterns) {
  if ("fastq_patterns" %in% names(patterns))
    patterns = patterns$fastq_patterns
  fq_info = parse_fastq_filenames(filenames, patterns)
  fq_info$LibNumber[fq_info$LibNumber == ""] = "X"
  new_filenames = sapply(seq_len(nrow(fq_info)), function(i) {
    if (fq_info$Read[i] == 1) {
      return(
        patterns$r1_uniform_pattern |>
          stringr::str_replace("ID", fq_info$ID[i]) |>
          stringr::str_replace("LibNumber", fq_info$LibNumber[i])
          )
    } else {
      return(
        patterns$r1_uniform_pattern  |>
          stringr::str_replace("(?<=[_.])1(?=[_.])", "2") |>
          stringr::str_replace("(?<=[_.])[Rr]1(?=[_.])", "R2") |>
          stringr::str_replace("ID", fq_info$ID[i]) |>
          stringr::str_replace("LibNumber", fq_info$LibNumber[i])
        )
    }
  })
  return(new_filenames)
}

get_sample_info = function(filenames, patterns) {
  fq_info = parse_fastq_filenames(filenames, patterns)
  fq_info$LibNumber[fq_info$LibNumber == ""] = "X"
  sample_info = tidyr::pivot_wider(
    fq_info, 
    id_cols = c("ID", "LibNumber"), 
    names_from = "Read",
    values_from = "file_full"
  )
  names(sample_info) = c("ID", "LibNumber", "R1_original_path", "R2_original_path")
  sample_info
}
