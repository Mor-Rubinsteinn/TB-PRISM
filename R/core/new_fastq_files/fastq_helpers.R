#' Parse sample ID, library number, and read number out of fastq filenames
#'
#' Tries each regex in `patterns` in turn against each filename (basename
#' only) until one matches, extracting the sample ID (capture group 2) and,
#' if present, the library number and read (R1/R2) marker. Capture group 2
#' is treated as a library number only when it doesn't itself look like a
#' read marker (`^(R?[12]|[12]P)$`) - patterns without a separate lib field
#' (`nolibnum`, `sra`) have the read marker directly in group 2, while
#' patterns with a lib field (`short`, `long`, `trimmomatic`) have the read
#' marker one group later, in group 3. Checking what group 2 actually
#' matched (rather than comparing the ID and lib capture groups' regex text
#' for equality) doesn't depend on those two groups happening to be spelled
#' identically in `filename_patterns.yml`. Errors if a filename matches
#' none of the given patterns.
#'
#' @param filenames Character vector of fastq file paths (or bare names).
#' @param patterns A list of regex patterns to try, each expected to
#'   capture the sample ID in group 2 and, depending on the pattern, a
#'   library number and/or read marker in later groups.
#' @return A data.frame with columns `file` (basename), `ID`, `LibNumber`
#'   (empty string if the pattern had no lib field), `Read` (`"1"` or
#'   `"2"`), and `file_full` (the original `filenames` entry), after
#'   confirming via [check_pair()] that every ID has exactly one R1 and one
#'   R2 file.
#' @noRd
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

        # Determined from what the regex actually captured (res), not by
        # grepl()-ing the whole filename for "R[12]"/"[12]P": a sample ID
        # or LibNumber that happens to contain that substring (e.g. an ID
        # like "TB1P05") used to pick the wrong branch, and the "[12]P"
        # branch in particular then required an exact "1P"/"2P" capture
        # group that wasn't there for patterns like a bare-digit "sra"
        # style, returning character(0) and crashing the whole batch.
        # res[1] is the full match and res[2] is the ID (by construction
        # never itself a read marker), so only later groups are checked;
        # the last matching group is used in case more than one somehow
        # qualifies.
        marker_idx = which(is_read_marker(res))
        marker_idx = marker_idx[marker_idx > 2]
        if (length(marker_idx) == 0)
          stop("Could not find a read (R1/R2) marker in filename: ", myfile)
        read_val = gsub("[^12]", "", res[marker_idx[length(marker_idx)]])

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

#' Verify every sample has exactly one R1 and one R2 fastq file
#'
#' @param fq_info A data.frame with columns `ID` and `Read` (as produced by
#'   [parse_fastq_filenames()]).
#' @return `NULL`, invisibly (via the implicit result of `lapply()`);
#'   called for its side effect of `stop()`-ing if any sample is missing an
#'   R1/R2 file or has more than one.
#' @noRd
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

#' Derive uniform target filenames for a batch of raw fastq files
#'
#' Parses each filename (see [parse_fastq_filenames()]), substitutes a
#' sample with no library number to `"X"`, then builds the corresponding
#' uniform filename from `patterns$r1_uniform_pattern` by substituting in
#' the `ID` and `LibNumber` placeholders - for R2 files, the pattern's `1`/
#' `R1` marker is first swapped to `2`/`R2` (matched only when flanked by
#' `_`/`.`, to avoid mangling a `1`/`R1` that happens to appear elsewhere
#' in the pattern).
#'
#' @param filenames Character vector of raw fastq file paths.
#' @param patterns A list of filename-pattern configuration; if it has a
#'   `fastq_patterns` element, that's used instead (so callers can pass
#'   either the fastq-specific sub-list or the full `filename_patterns`
#'   config).
#' @return A character vector, parallel to `filenames`, of the
#'   corresponding uniform target filenames.
#' @noRd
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

#' Pivot parsed fastq filenames into one row per sample, with R1/R2 paths as columns
#'
#' @param filenames Character vector of raw fastq file paths.
#' @param patterns Regex patterns passed through to
#'   [parse_fastq_filenames()].
#' @return A data.frame with columns `ID`, `LibNumber`, `R1_original_path`,
#'   and `R2_original_path` - one row per sample/library combination.
#' @noRd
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
