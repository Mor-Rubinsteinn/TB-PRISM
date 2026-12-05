#' Determine the sequencing run name for a sample's report
#'
#' `runby` selects the method: `"skip"` (or empty/missing) leaves it blank,
#' `"origdirname"` derives it from the fastq file's parent directory (see
#' [get_seqrun_from_file()]), `"ask_user"` prompts interactively.
#'
#' @param runby One of `""`/`"skip"`, `"origdirname"`, `"ask_user"`.
#' @param filename Path to the sample's original fastq file, used when
#'   `runby = "origdirname"`.
#' @return The sequencing run name (possibly `""`).
#' @noRd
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
    filerun = ask_user(msg = question, default = "")
  }
  return(filerun)
}

#' Determine the sequencing date for a sample's report
#'
#' `dateby` selects the method: `"skip"` (or empty/missing) leaves it
#' blank, `"seqfile_date"` uses the fastq file's modification date (see
#' [date_created()]), `"ask_user"` prompts interactively.
#'
#' @param dateby One of `""`/`"skip"`, `"seqfile_date"`, `"ask_user"`.
#' @param filename Path to the sample's original fastq file, used when
#'   `dateby = "seqfile_date"`.
#' @return The sequencing date (possibly `""`).
#' @noRd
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
    filedate = ask_user(msg = question, default = "",
                        datatype = "date"
    )
  }
  return(filedate)
}

#' Get a file's modification date
#'
#' @param filename Path to the file.
#' @return A `Date` (the file's `mtime`, despite the function name - `mtime`
#'   is the closest thing to a creation date generally available).
#' @noRd
date_created = function(filename) {
  as.Date(file.info(filename)$mtime)
}

#' Determine the sequencing platform for a sample's report
#'
#' `platformby` selects the method: `"skip"` (or empty/missing) leaves it
#' blank, `"ask_user"` prompts interactively.
#'
#' @param platformby One of `""`/`"skip"`, `"ask_user"`.
#' @return The sequencing platform name (possibly `""`).
#' @noRd
# Get a the sequencing platform of a sequencing run
get_seqplatform = function(platformby ="") {
  if (length(platformby) ==0 || platformby == "")
    platformby = "skip"

  filerun = switch(platformby,
                   skip = "",
                   ask_user = "ask_user")
  if (platformby == "ask_user") {
    question = "Please enter sequencing platform"
    filerun = ask_user(msg = question, default = "")
  }
  return(filerun)
}


#' Derive a sequencing run name from a fastq file's parent directory name
#'
#' @param filename Path to the sample's fastq file.
#' @return The basename of `filename`'s parent directory.
#' @noRd
get_seqrun_from_file = function(filename) {
  basename(dirname(filename))
}


#' Flag a sample as a possible mixed/contaminated culture from Kraken2 results
#'
#' For each taxonomic `level` configured in `cutoffs` (e.g. species,
#' sub-species), checks whether the sample's top hit at that level matches
#' the expected taxon *and* whether that taxon's read percentage falls
#' below the configured cutoff - a low percentage for the expected taxon
#' suggests reads from another organism are present too.
#'
#' @param kraken One sample's row of Kraken2 summary results, with columns
#'   like `"1st <level>"` and `"1st <level> percent"`.
#' @param cutoffs Named list (by taxonomic level) of `list(<expected taxon
#'   name> = <minimum percent>)`.
#' @return `TRUE` if any configured level's top-taxon percentage is below
#'   its cutoff, `FALSE` otherwise.
#' @noRd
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

#' Reorder a results table to match a given sample ID order, padding gaps
#'
#' Locates the sample ID column of `df` (first trying an exact
#' `"SampleID"` match, then any column name containing `"ID"`), and
#' reorders `df`'s rows to follow the order of `ids`. Any ID present in
#' `ids` but missing from `df` gets an empty placeholder row inserted (with
#' just the ID filled in) so the result always has exactly `length(ids)`
#' rows in `ids`' order - callers can then safely index/cbind by position.
#'
#' @param ids The full, ordered list of sample IDs the result should cover.
#' @param df A results table with a sample-ID column.
#' @param dfname Label for `df` used in the missing-samples warning/error
#'   message.
#' @param warn If `TRUE` (default), log a warning listing any IDs missing
#'   from `df`.
#' @return `df` reordered (and padded with blank rows) to match `ids`.
#' @noRd
sort_table = function(ids,
                      df,
                      dfname = "Table",
                      warn = TRUE) {
  idcolumn = grep("SampleID", ignore.case = T, names(df))
  if (length(idcolumn) ==0)
    idcolumn = grep("ID", ignore.case = T, names(df))
  if (length(idcolumn) == 0)
    stop("Could not find sample ID column in", dfname)
  idcolumn = idcolumn[1]
  if (!all(ids %in% df[[idcolumn]])) {
    missing = setdiff(ids, df[[idcolumn]])
    if (warn)
      logger::log_warn(paste(
        paste(
          dfname, "missing the following results:"),
        paste(missing, collapse = "\n"),
        sep = "\n"))
    newdf = matrix(data = rep("", length(missing)*(ncol(df))),
               nrow = length(missing),
               ncol = ncol(df),
               dimnames = list(NULL, names(df)))
    newdf[,idcolumn] = missing
    df = rbind(df, newdf)
  }
  df = df[order(df[[idcolumn]])[rank(ids)], ]
  return(df)
}

#' Build the taxonomy columns of the final report from Kraken2 results
#'
#' Reorders the Kraken2 summary to match `metadata`'s sample order
#' (see [sort_table()]), extracts the top species/sub-species calls, blanks
#' the sub-species column for *M. canettii* (its "sub-species" call is not
#' meaningful/reportable there), and flags samples as possible mixtures (see
#' [is_mixture()]).
#'
#' @param metadata Sample metadata with an `ID` column, in report order.
#' @param kraken The Kraken2 summary table (see
#'   [read_project_kraken_summary()]), or `NULL` when Kraken2 was skipped,
#'   in which case every sample's species is "Not checked (Kraken2 skipped)".
#' @param mix_cutoff Cutoff config passed through to [is_mixture()].
#' @return A data.frame with `species`, `sub-species`, and `comment`
#'   columns, one row per `metadata` row.
#' @noRd
get_taxonomy_info = function(metadata,
                             kraken,
                             mix_cutoff) {
  # Kraken2 skipped (read_taxonomy_policy: skip): nothing to report.
  if (is.null(kraken))
    return(data.frame(species = rep("Not checked (Kraken2 skipped)", nrow(metadata)),
                      `sub-species` = "", comment = "", check.names = FALSE))
  kraken = sort_table(ids = metadata$ID, df = kraken, dfname = "Kraken2 summary")
  toptaxa = kraken[c("1st species", "1st sub-species")]
  names(toptaxa) = gsub("1st ", "", names(toptaxa))
  toptaxa$`sub-species`[grep("^Mycobacterium canettii", toptaxa$`sub-species`)] <- ""
  mixture = sapply(seq_len(nrow(kraken)), function(i) 
    is_mixture(kraken[i, ], cutoffs = mix_cutoff))
  comment = rep("", nrow(metadata))
  comment[mixture] = "Suspected mixture"
  return(data.frame(toptaxa, comment = comment, check.names = F))
}

#' Build the H37Rv-mapping columns of the final report from MTBseq statistics
#'
#' Reads and reorders the MTBseq general statistics file to match
#' `metadata`'s sample order (`warn = FALSE` since missing entries are
#' expected/tolerated here), extracts coverage/mapping columns, and
#' converts the `"Total Bases"` fractions MTBseq reports into percentages
#' for display.
#'
#' @param metadata Sample metadata with an `ID` column, in report order.
#' @param statfile Path to the MTBseq general statistics file.
#' @return A data.frame with `Median coverage depth`, `% of reads mapped`,
#'   `Any coverage breadth`, `Unambiguous coverage breadth` columns, one row
#'   per `metadata` row.
#' @noRd
get_mapping_info = function(metadata,
                            statfile) {
  mapstat = io_read_table(statfile)
  missing = setdiff(metadata$ID, mapstat$SampleID)
  mapstat = sort_table(ids = metadata$ID, df = mapstat, dfname = statfile, warn = FALSE)
  mapstat = mapstat[c("(Any) Coverage median",
                      "% Mapped Reads",
                      "% (Any) Total Bases",
                      "% (Unambiguous) Total Bases")]
  
  # The original MTBseq output file contains fraction instead of percentage
  x = !metadata$ID %in% missing
  mapstat$`% (Any) Total Bases`[x] = 
    paste0(100 * as.numeric(mapstat$`% (Any) Total Bases`[x]), "%")
  mapstat$`% (Unambiguous) Total Bases`[x] = 
    paste0(100 * as.numeric(mapstat$`% (Unambiguous) Total Bases`[x]), "%")

  names(mapstat) = c("Median coverage depth",
                     "% of reads mapped",
                     "Any coverage breadth",
                     "Unambiguous coverage breadth")
  return(mapstat)
}

#' Append a row of underscores as a visual separator after a report block
#'
#' Any `NA` in `df` is first replaced with the literal string `"NA"` so the
#' separator-width calculation (and the printed report) doesn't choke on
#' missing values.
#'
#' @param df A data.frame block (e.g. one drug's rows in a resistance
#'   report).
#' @return `df` with one extra row appended, each column filled with a run
#'   of underscores as wide as that column's widest value.
#' @noRd
add_end_line = function(df) {
  df[is.na(df)] <- "NA"
  l = lapply(df, function(x)
    paste(rep("_", max(nchar(x))), collapse = ""))
  return(rbind(df, l))
}

