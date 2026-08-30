#' Merge this run's Kraken2 summary into the cross-run history table
#'
#' If either table is empty, simply returns the other. If none of the
#' overlapping samples (per `kraken_compare`) actually differ, appends only
#' the genuinely-new samples. Otherwise, applies `update_policy` to the
#' samples that do differ (see [ask_user_kraken_update()] for the
#' `"ask_user"` case): `"skip"` keeps the old rows for pre-existing
#' samples and adds only new ones, `"replace"` overwrites pre-existing
#' samples' rows with this run's, and `"quit"` aborts entirely. Uses
#' [rbind_by_name()] rather than plain `rbind()`/`dplyr::bind_rows()`: the
#' `"replace"` branch's first argument can be a zero-row data.frame (every
#' sample being replaced), which `rbind()` doesn't validate/reorder columns
#' against, and `dplyr::bind_rows()` errors if the same column has a
#' different type between the two tables (real Kraken2 output can vary
#' there across runs) - `rbind_by_name()` gets `rbind()`'s permissive type
#' coercion while still avoiding the column-reordering bug.
#'
#' @param new_kraken A data.frame of this run's Kraken2 summary results,
#'   with a `SampleID` column.
#' @param all_kraken A data.frame of all previous runs' Kraken2 summary
#'   results.
#' @param kraken_compare A named list (by `SampleID`) of comparison results
#'   for overlapping samples, as returned by [compare_kraken_results()];
#'   each element has a `diff_table` giving the differing columns (0 rows
#'   if identical).
#' @param update_policy Policy string for genuinely-differing samples: one
#'   of `"skip"`, `"replace"`, `"ask_user"`, or `"quit"`.
#' @return The merged table of Kraken2 results, including this run's
#'   samples.
#' @noRd
update_all_kraken = function(new_kraken,
                             all_kraken,
                             kraken_compare,
                             update_policy) {
  if (length(all_kraken) ==0 || nrow(all_kraken) == 0) return(new_kraken)
  if (length(new_kraken) ==0 || nrow(new_kraken) == 0) return(all_kraken)
  if (length(kraken_compare) == 0) {
    return(rbind_by_name(all_kraken, new_kraken))
  }
  ndiff = sapply(lapply(kraken_compare, "[[", "diff_table"), nrow)
  if (sum(ndiff) == 0) {
    return(rbind_by_name(all_kraken,
                         new_kraken[!new_kraken$SampleID %in% all_kraken$SampleID, ]))
  }

  kraken_compare = kraken_compare[ndiff>0]

  # rbind_by_name(), not rbind(): the "replace" branch's first argument
  # can be a zero-row data.frame (every sample in all_kraken is being
  # replaced), and rbind() doesn't validate/reorder columns against a
  # zero-row first argument. Not dplyr::bind_rows() either - it aligns by
  # column name too, but errors if the same column has a different type
  # between the two tables (real kraken2 output can vary there across
  # runs), where rbind() just coerces.
  all_kraken = switch (update_policy,
          "skip" =
            rbind_by_name(all_kraken, new_kraken[!new_kraken$SampleID %in% all_kraken$SampleID, ]),
          "replace" =
            rbind_by_name(all_kraken[!all_kraken$SampleID %in% new_kraken$SampleID, ], new_kraken),
            ask_user = ask_user_kraken_update(all_kraken = all_kraken,
                                            new_kraken = new_kraken,
                                            kraken_compare = kraken_compare),
          "quit" = stop("Aborting: kraken2 results differ from a previous run."),
          stop("Invalid choice of kraken update policy")
          )
  return(all_kraken)
}
