#' `rbind()`, but safe against column reordering
#'
#' `rbind()`, but safe against column reordering: `rbind()` silently takes
#' `y`'s column order (not `x`'s) whenever `x` has zero rows, even when
#' both have the exact same column names - a real risk here since several
#' callers `rbind()` an accumulator that starts as a zero-row slice of one
#' table with rows from a second, independently-built table.
#'
#' `dplyr::bind_rows()` avoids that by aligning on column name, but it's
#' stricter than `rbind()` about column *type*: it errors if the same
#' column is (for example) character in one data.frame and numeric in the
#' other, even when one side contributes zero rows. Real Kraken2/MTBseq
#' output can vary in a column's inferred type across runs, so that
#' strictness turned a rare corruption risk into a routine crash.
#' Reordering `y` to match `x`'s column order first, then calling plain
#' `rbind()`, keeps `rbind()`'s permissive type coercion while still
#' avoiding the reordering bug.
#'
#' @param x A data.frame; its column order is preserved in the result.
#' @param y A data.frame with the same set of column names as `x` (order
#'   may differ). Errors otherwise.
#' @return `rbind(x, y)`, with `y`'s columns first reordered to match `x`.
#' @noRd
rbind_by_name = function(x, y) {
  if (!setequal(names(x), names(y)))
    stop("Cannot combine tables with different columns:\n",
        "  only in first table: ", paste(setdiff(names(x), names(y)), collapse = ", "), "\n",
        "  only in second table: ", paste(setdiff(names(y), names(x)), collapse = ", "))
  y = y[names(x)]
  rbind(x, y)
}
