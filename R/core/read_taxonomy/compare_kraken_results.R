#' Compare this run's Kraken2 summary against the cross-run history, per sample
#'
#' For every sample in `kraken` that also appears in `all_kraken` (i.e. it
#' was already run through Kraken2 before, possibly in a different project
#' or with a different database version), compares the two summary rows
#' (see [get_kraken_diff()]) and classifies the result as identical,
#' similar-enough (within `kraken_compare_cutoffs`, see [is_similar()]), or
#' meaningfully different, logging a message either way.
#'
#' @param kraken A data.frame of this run's Kraken2 summary results, with a
#'   `SampleID` column.
#' @param all_kraken A data.frame of all previous runs' Kraken2 summary
#'   results (across every project), with a `SampleID` and `dir` column.
#' @param kraken_compare_cutoffs A list of thresholds under which a
#'   difference is still considered "similar" (see [is_similar()] for the
#'   recognized names); differences are treated strictly if this is empty.
#' @return `NULL` if no sample in `kraken` appears in `all_kraken`.
#'   Otherwise a named list (one element per overlapping sample, named by
#'   `SampleID`) of `list(msg, diff_table)` pairs: `msg` is a
#'   human-readable summary sentence, and `diff_table` is the data.frame of
#'   differences from [get_kraken_diff()] (0 rows if identical).
#' @noRd
compare_kraken_results = function(kraken,
                                  all_kraken,
                                  kraken_compare_cutoffs) {

  New_results_msg =
    "No previous results."
  same_results_msg =
    "The previous results are the same as the present one."
  similar_results_msg =
    paste("The previous results are from dir,",
          "\nand they are similar to the present one.")
  different_results_msg =
    paste("The previous results are from dir,",
          "\nand they are the different from the present one.")

  id_in_all = kraken$SampleID %in% all_kraken$SampleID
  if (all(!id_in_all)) return(NULL)
  kraken_compare = lapply(kraken$SampleID[id_in_all], function(id) {

    id_kraken = kraken[kraken$SampleID == id, ] |>
      df_numeric()
    id_kraken_inall = all_kraken[all_kraken$SampleID == id, names(kraken)] |>
      df_numeric()
    id_diff = get_kraken_diff(id_kraken,
                              id_kraken_inall)

    if (nrow(id_diff) ==0)
      msg = same_results_msg else {
      if (is_similar(id_diff, kraken_compare_cutoffs))
        msg = similar_results_msg else
        msg = different_results_msg
    }

    msg = gsub("dir", all_kraken[all_kraken$SampleID == id, "dir"], msg)
    msg = paste0(id, ": ", msg)
    return(list(msg = msg, diff_table = id_diff))
  })
  names(kraken_compare) = kraken$SampleID[id_in_all]
  logger::log_info("Kraken results already found for the following samples:")
  for (x in kraken_compare) {
    logger::log_info(x$msg)
    if (nrow(x$diff_table) > 0)
      logger::log_info(diff_table2msg(x$diff_table))
    logger::log_info("\n")
  }

  return(kraken_compare)
}

#' Convert any column that parses cleanly as numeric to numeric
#'
#' Leaves a column untouched (including its `NA`s) if `as.numeric()`
#' produces a different pattern of `NA`s than the original - i.e. only
#' converts columns where every non-`NA` value genuinely parses as a
#' number, so a text column that happens to contain some numeric-looking
#' values isn't silently coerced.
#'
#' @param df A data.frame.
#' @return `df` with columns replaced by their numeric version wherever
#'   that conversion is lossless with respect to `NA`s.
#' @noRd
df_numeric = function(df) {
  df |>
  dplyr::mutate(
    dplyr::across(
      dplyr::everything(),
      function(x) {
        x_num <- suppressWarnings(as.numeric(x))
        if (all(is.na(x_num) == is.na(x))) x_num else x
      }
    )
  )
}

#' Diff two Kraken2 summary rows for the same sample
#'
#' Compares `id_kraken` and `id_kraken_inall` (already reduced to a single
#' sample's row each) column by column, ignoring any column whose name
#' starts with `"dir"` (the origin-directory bookkeeping column, not part
#' of the actual Kraken2 result), and collects every column where the
#' values differ.
#'
#' @param id_kraken A single-row data.frame/list: this run's summary
#'   values for the sample.
#' @param id_kraken_inall A single-row data.frame/list, with the same
#'   column names as `id_kraken`: the previous run's summary values.
#' @return A data.frame with one row per differing column (row names are
#'   the column names) and two columns, `"Previous run"` and `"This run"`.
#' @noRd
get_kraken_diff = function(id_kraken,
                           id_kraken_inall) {
  # Ignoring the directory category when comparing two results
  id_kraken = id_kraken[grep("^dir", names(id_kraken), ignore.case = T, invert = T)]
  id_kraken_inall = id_kraken_inall[grep("^dir", names(id_kraken_inall), ignore.case = T, invert = T)]
  # NA-safe inequality: plain `==` returns NA (not FALSE) whenever either
  # side is NA, which would put stray NAs into the logical index below. A
  # position differs when exactly one side is NA - a category that was
  # classified before and now isn't, or vice versa, is a real change worth
  # reporting, not something to silently drop - or when both are non-NA
  # and unequal; both NA is not a difference.
  differs = xor(is.na(id_kraken), is.na(id_kraken_inall)) |
    (!is.na(id_kraken) & !is.na(id_kraken_inall) &
       unlist(id_kraken) != unlist(id_kraken_inall))
  # as.character() rather than bare unlist(): when `differs` is all-FALSE
  # (nothing changed - now a real, common outcome once NA-vs-NA correctly
  # stops counting as a difference), id_kraken_inall[differs]/id_kraken[differs]
  # are empty lists, and unlist() on an empty list returns NULL rather than
  # a zero-length vector - data.frame(NULL, NULL) silently collapses to
  # zero columns instead of two zero-row columns, so the colnames<- below
  # would fail with a length-mismatch error.
  differences_table = data.frame(as.character(unlist(id_kraken_inall[differs])),
                                 as.character(unlist(id_kraken[differs])))
  rownames(differences_table) = names(id_kraken)[differs]
  colnames(differences_table) = c("Previous run", "This run")
  return(differences_table)
}

#' Decide whether a Kraken2 diff table still counts as "similar enough"
#'
#' Often, for different versions of the database, or different analysis
#' runs of the same sequencing, there may be slight differences in the
#' Kraken2 results. These cases may still be considered similar results.
#' The differences are usually in the annotations that get few reads
#' assigned to them, or there may be small differences in the percentages
#' of reads assigned to a taxon. This progressively discards rows of
#' `diff_table` that fall within the configured tolerances (an annotation
#' whose percentage never exceeds `max_percentge` in either run, or a
#' percentage that changed by less than `percentage_diff`) and returns
#' whether anything is left worth flagging.
#'
#' @param diff_table A data.frame of differing rows/columns, as returned by
#'   [get_kraken_diff()].
#' @param kraken_compare_cutoffs A list of tolerances; recognized names are
#'   `max_percentge` (ignore an annotation whose percentage is below this
#'   in both runs) and `percentage_diff` (ignore a percentage difference
#'   smaller than this). If empty, no tolerance is applied and any
#'   difference at all counts as "not similar".
#' @return `TRUE` if every difference in `diff_table` falls within the
#'   configured tolerances (or `diff_table` was already empty), `FALSE`
#'   otherwise.
#' @noRd
is_similar = function(diff_table, kraken_compare_cutoffs) {
  # Ignoring different annotations,
  # when the percentage of reads for these annotation are
  # bellow cutoff
  if (length(kraken_compare_cutoffs) == 0)
    return(nrow(diff_table) == 0)

  # Rows in diff_table referring to percentage difference
  p = !(diff_table$`This run` |>
          as.numeric() |>
          suppressWarnings() |>
          is.na())
  if (sum(p) == 0)
    return(nrow(diff_table) == 0)

  # ptable = apply(diff_table[p, ], 2, as.numeric, simplify = F)
  # rownames(ptable) = rownames(diff_table)[p]
  ptable = diff_table[p, ]
  for (i in names(ptable)) ptable[[i]] = as.numeric(ptable[[i]])

  # Ignoring annotations with percentage of reads smaller than cutoff
  if ("max_percentge" %in% names(kraken_compare_cutoffs)) {
    max_p = kraken_compare_cutoffs$max_percentge
    x = apply(ptable < max_p, 1, all)
    if (any(x)) {
      ind = which(p)[x]
      ptable = ptable[!x,]
      ignore = gsub(" *(p|P)ercentage.*", "", rownames(diff_table)[ind])
      x = sapply(ignore, function(x) grep(x, rownames(diff_table)))
      diff_table = diff_table[-unlist(x), ]
      if (nrow(diff_table) == 0) return(TRUE)
    }
  }

  # Ignoring differences in percentage of reads smaller than cutoff
  if ("percentage_diff" %in% names(kraken_compare_cutoffs)) {
    pdiff = kraken_compare_cutoffs$percentage_diff
    x = abs(ptable[, 1] - ptable[, 2]) < pdiff
    if (any(x)) {
      ignore = rownames(ptable)[x]
      ptable = ptable[!x,]
      diff_table = diff_table[!rownames(diff_table) %in% ignore, ]
      if (nrow(diff_table) == 0) return(TRUE)
    }
  }
  return(nrow(diff_table) == 0)
}

#' Render a diff table as a fixed-width, tab-separated text block
#'
#' Pads every column (including the row-name column, moved to the front
#' with a blank header) with trailing spaces so that values line up when
#' displayed in a monospaced log, then joins everything with tabs and
#' newlines.
#'
#' @param diff_table A data.frame of differences, as returned by
#'   [get_kraken_diff()].
#' @return A single character string: the header row plus one line per
#'   difference, tab-separated and column-aligned.
#' @noRd
diff_table2msg = function(diff_table) {
  diff_table = data.frame(rownames(diff_table), diff_table, check.names = F)
  names(diff_table)[1] = ""
  # Keeping a similar position for all text in the same column
  for(i in seq_len(length(diff_table))) {
    mn = max(nchar(c(names(diff_table)[i], diff_table[[i]])))
    diff_table[[i]] = paste0(diff_table[[i]], strrep(" ", mn-nchar(diff_table[[i]])))
    names(diff_table)[i] = paste0(names(diff_table)[i], strrep(" ", mn-nchar(names(diff_table)[i])))
  }
  msg = paste(c(paste(colnames(diff_table), collapse = "\t"),
                apply(diff_table, 1, paste, collapse = "\t")),
              collapse = "\n")
  msg
}
