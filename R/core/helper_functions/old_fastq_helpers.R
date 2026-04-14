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

  fq_info
}

# Getting a data.frame with file names and their samples and pair and 
# making sure each sample has exactly one R1 file and one R2 file
check_pair = function(fq_info) {
  pair_table = table(fq_info$ID, fq_info$Read)
  lapply(1:2, function(read) {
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

# Getting a name of a file and checking if it's a fastq file by its name
is_fastq = function(myfile, patterns) {
  myfile = basename(myfile)
  for (pattern in patterns) {
    m <- regexec(pattern, myfile)
    res <- regmatches(myfile, m)[[1]]
    if (length(res) > 0)
      return(TRUE)
  }
  return(FALSE)
}

fastq_uniformat = function(filenames, 
                           patterns) {
  fq_info = parse_fastq_filenames(filenames, patterns$fastq_patterns)
  new_filenames = sapply(1:length(fq_info), function(i) {
    if (fq_info$Read[i] == 1) {
      return(
        sub("ID", fq_info$ID[i], 
            sub("LibNumber", fq_info$LibNumber[i], 
                patterns$r1_uniform_pattern))
      )
    } else {
      return(
        sub("ID", fq_info$ID[i], 
            sub("LibNumber", fq_info$LibNumber[i], 
                sub("1", "2", 
                    patterns$r1_uniform_pattern)))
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
  




# Parsing the names of a list of fastq files and getting the sample IDs.
# returning a data.frame with the columns ID and LibNumber, containing the
# sample IDs and the library number from the sequencing run.
fastq_2_sample_id <- function(filenames) {
  # filenames = normalizePath(filenames)
  r1 <- filenames[grep("_R*1", filenames)]
  parts <- strsplit(r1, "_")
  
  if (any(lengths(parts) < 2)) {
    stop("Some FASTQ files do not follow the expected naming convention")
  }
  
  if (any(lengths(parts) < 3)) {
    parts[lengths(parts) < 3] <-
      lapply(parts[lengths(parts) < 3], function(x) c(x[1], "X", x[2]))
  }
  
  data.frame(
    ID = vapply(parts, `[[`, character(1), 1),
    LibNumber = vapply(parts, `[[`, character(1), 2),
    stringsAsFactors = FALSE
  )
}

split_parenthesis_pattern = function(pattern) {
  pattern_split = strsplit(pattern, split = "\\)\\(")[[1]];
  pattern_split = gsub("[()]", "", pattern_split)
  return(pattern_split)
}

split_delemited_pattern = function(pattern) {
  x = gregexpr("\\[\\^[^\\]]*\\][*+1-9]", pattern)[[1]]
  match.length = attr(x, "match.length")
  if (x[1] == 1)
    pattern_parts = substring(pattern, 1,  match.length[1]) else
      pattern_parts = character() 
  i = 1
  while (i < length(x)) {
    pattern_parts = 
      c(pattern_parts, 
        substring(pattern, x[i]+ match.length[i], x[i+1]-1), 
        substring(pattern, x[i+1], x[i+1] + match.length[i+1]-1))
    i= i+1
  }
  if (x[i] + match.length[i] <= nchar(pattern))
    pattern_parts = 
    c(pattern_parts,
      substring(pattern, x[i] + match.length[i], nchar(pattern)))
  return(pattern_parts)
  
}


# Give uniform names to the files that final files
dest_name = function(filenames, r1_pattern, r1_dest_pattern) {
  dest_filenames = character(length(filenames))

  # Decifering the desired pattern of the destination file name. It is composed of 
  # sample specific part, which may be divided to several parts such as sample name 
  # library id etc. Then follows a pairend parts which indicates if its read 1 or 2, 
  # and an extention to indicate its a fastq file.
  r1_dest_pattern_split = split_parenthesis_pattern(r1_dest_pattern)
  dest_pattern_sample = r1_dest_pattern_split[1]
  dest_pattern_sample_parts = split_delemited_pattern(dest_pattern_sample)
  r1_dest_pattern_pair = r1_dest_pattern_split[grep("1", r1_dest_pattern_split)]
  dest_pattern_fq = r1_dest_pattern_split[length(r1_dest_pattern_split)]
  dest_pattern_fq = gsub("(\\[|\\])", "", gsub("\\$$", "", dest_pattern_fq))
  
  # Dividing the names of the R1 files into 3 equivilent parts. Each part will be
  # changed separately to the desired form
  r1 = grep(r1_pattern, filenames)
  part1_pair = regexpr(r1_pattern, filenames[r1])
  part1_sample = substring(filenames[r1], 1, part1_pair-1)
  p1_sample = character(length(r1))
  for (s in dest_pattern_sample_parts) {
    i = regexpr(s, part1_sample)
    x = i >0
    p1_sample[x] = paste0(p1_sample, substring(part1_sample, i, i+attr(i, "match.length")-1))[x]
    if (any(!x)) {
      if (length(grep(s, "X")) >0)
        p1_sample[!x] = paste0(p1_sample[!x], "X") else
        p1_sample[!x] = paste0(p1_sample[!x], s)
    }
    part1_sample = substring(part1_sample, i+attr(i, "match.length"), nchar(part1_sample))
  }
  dest_filenames[r1] = paste0(p1_sample, r1_dest_pattern_pair, dest_pattern_fq)
  
  r2_pattern = gsub("1", "2", r1_pattern)
  r2 = grep(r2_pattern, filenames)
  part2_pair = regexpr(r2_pattern, filenames[r2])
  part2_sample = substring(filenames[r2], 1, part2_pair-1)
  p2_sample = character(length(r2))
  for (s in dest_pattern_sample_parts) {
    i = regexpr(s, part2_sample)
    x = i >0
    p2_sample[x] = paste0(p2_sample, substring(part2_sample, i, i+attr(i, "match.length")-1))[x]
    if (any(!x)) {
      if (length(grep(s, "X")) >0)
        p2_sample[!x] = paste0(p2_sample[!x], "X") else
          p2_sample[!x] = paste0(p2_sample[!x], s)
    }
    part2_sample = substring(part2_sample, i+attr(i, "match.length"), nchar(part2_sample))
  }
  r2_dest_pattern_pair = gsub("1", "2", r1_dest_pattern_pair)
  dest_filenames[r2] = paste0(p2_sample, r2_dest_pattern_pair, dest_pattern_fq)
  dest_filenames = gsub("\\\\", "", dest_filenames)
  return(dest_filenames)
 }

get_sample_ids = function(filenames, r1_pattern) {
  r2_pattern = gsub("1", "2", r1_pattern)
  r1_filenames = filenames[grep(r1_pattern, filenames)]
  r2_filenames = filenames[grep(r2_pattern, filenames)]
  
}

# Checking that fastq files follow the name convention 
# If the <librarynumber> is missing, adding X as the library number
check_file_names = function(seqfiles, fastq_pattern, pairend_pattern) {
  # seqfiles = normalizePath(seqfiles)
  seqfiles = gsub("/+", "/", seqfiles)
  notfastq = grep(fastq_pattern, seqfiles, invert = T)
  m = character()
  if (length(notfastq) >0) {
    m = paste(c(m, paste("The following files don't match the pattern", fastq_pattern), 
                "and therefore they don't follow file names convention:", 
                seqfiles[notfastq]), collapse="\n")
    seqfiles = seqfiles[-notfastq]
    if (length(seqfiles) == 0) return(m)
  }
  x = grep(pairend_pattern, basename(seqfiles), invert = T)
  if (length(x)>0) {
    m = paste(c(m, "The following files don't follow file names convention:", 
                seqfiles[x], paste("file names are expected to contain", pairend_pattern)),
              collapse="\n")
    seqfiles = seqfiles[-x]
    if (length(seqfiles) == 0) return(m)
  } 
  seq_files = strsplit(basename(seqfiles), split = "_")
  x = sapply(seq_files, length)<2
  if (sum(x)>0) {
    m = paste(c(m, "The following files don't follow file names convention:", 
                seqfiles[x]), collapse="\n")
    seqfiles = seqfiles[-x]
    if (length(seqfiles) == 0) return(m)
  }
  return(m)
}

# Checking that the files have pairends
check_fastq_pairs = function(seqfiles, r1_pattern) {
  m = character()
  # seqfiles = normalizePath(seqfiles)
  seqfiles = gsub("/+", "/", seqfiles)
  filenames = basename(seqfiles)
  # R1 files in the seqfiles list of files
  r1 = grep(r1_pattern, filenames)
  R1 = seqfiles[r1]
  # R2 files in the seqfiles list of files
  r2_pattern = gsub("1", "2", r1_pattern)
  R2 = seqfiles[grep(r2_pattern, filenames)]
  # R2 files if all fastq files in seqfiles were matching pairs
  eR2 = file.path(dirname(seqfiles)[r1], gsub(r1_pattern, "\\12\\2", basename(R1)))
  # R2 exists without its R1:
  noR1 = setdiff(R2, eR2)
  noR1 = file.path(dirname(noR1), gsub(r2_pattern, "\\11\\2", basename(noR1)))
  if (length(noR1)) {
    m = paste(c(m, "Missing R1 files", noR1, collapse ="\n"))
  }
  # R1 exists without its R2
  noR2 = setdiff(eR2, R2)
  if (length(noR2) >0) {
    m = paste(c(m, "Missing R2 files", noR2), collapse ="\n")
  }
  return(m)
}

# If the name of the file is not of the form <samplename>_<librarynumber>....
# adding X as the library number
add_lib_num = function(seqfiles) {
  R1 = seqfiles[grep("_R1", seqfiles)]
  R1x = strsplit(R1, split = "_")
  x = sapply(R1x, length)<2
  if (sum(x)>0) {
    a = R1[x]
    m = paste(c("The following files don't follow file names convention:", a, 
                "exectution is stopped"), collapse="\n")
  } 
  x = sapply(R1x, length)<3
  if (sum(x)>0) {
    R1x[x] <- lapply(R1x[x], function(r1x) c(r1x[1], "X", r1x[2]))
  }
  
}

# Getting filenames and a pattern, and extracting sample id and library number.
# Returning a data.frame with sample id and library number.
get_sample_id_lib = function(filename, pattern) {
  pattern_split = split_parenthesis_pattern(pattern)
  pattern_sample = pattern_split[1]
  pattern_sample_parts = split_delemited_pattern(pattern_sample)
  pattern_pair = pattern_split[grep("1", pattern_split)]
  if (length(grep(pattern_pair, filename)) == 0)
    pattern_pair = gsub("1", "2", pattern_pair)

  # Dividing the names of the R1 files into 3 equivilent parts. Each part will be
  # changed separately to the desired form
  part_pair = regexpr(pattern_pair, filename)
  part_sample = substring(filename, 1, part_pair-1)
  i = regexpr(pattern_sample_parts[1], part_sample)
  if (i<=0) stop(paste("Filename", filename, 
                            "do not match the pattern", pattern))
  ID = substring(part_sample, i, i+attr(i, "match.length")-1)
  part_sample = substring(part_sample, i+attr(i, "match.length"), nchar(part_sample))
  LibNumber = rep("X", length(id))
  if (nchar(part_sample) == 0) return(data.frame(ID = ID, LibNumber = LibNumber))
  i = regexpr(pattern_sample_parts[2], part_sample[x])
  if (length(grep("\\[\\^[^\\]]*\\][*+1-9]", pattern_sample_parts[2])) >0) {
    LibNumber = substring(part_sample[x], i, i+attr(i, "match.length")-1)
  } else {
    part_sample = substring(part_sample[x], i+attr(i, "match.length"), 
                                nchar(part_sample))
    if (nchar(part_sample) == 0) return(data.frame(ID = ID, LibNumber = LibNumber))
    if (length(pattern_sample_parts) >= 3) {
      i = regexpr(pattern_sample_parts[3], part_sample)
      LibNumber = substring(part_sample, i, i+attr(i, "match.length")-1)
    }
  }
  return(data.frame(ID = ID, LibNumber = LibNumber))
}


# Checking that the files match the sampleid table
sampleid_match_fastqfiles = function(sampleid, input_files, r1_pattern) {
  m = character()
  x = lapply(sampleid$ID, function(id) 
    grep(id, input_files[grep(r1_pattern, input_files)]))
  if (any(sapply(x, length) ==0)) 
    m = paste(c(m, "Could not find R1 files for", 
                sampleid$ID[sapply(x, length) ==0]), collapse = "\n")
  if (any(sapply(x, length) >1)) 
    m = paste(c(m, "Found more than one R1 file for", 
                sampleid$ID[sapply(x, length) >1]), collapse = "\n")
  r2_pattern = sub("1", "2", r1_pattern)
  x = lapply(sampleid$ID, function(id) 
    grep(id, input_files[grep(r2_pattern, input_files)]))
  if (any(sapply(x, length) ==0)) 
    m = paste(c(m, "Could not find R2 files for", 
                sampleid$ID[sapply(x, length) ==0]), collapse = "\n")
  if (any(sapply(x, length) >1)) 
    m = paste(c(m, "Found more than one R2 file for", 
                sampleid$ID[sapply(x, length) >1]), collapse = "\n")
  return(m)
}
