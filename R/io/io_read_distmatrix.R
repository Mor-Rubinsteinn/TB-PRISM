#' Read a ragged, lower-triangular pairwise distance matrix file into a symmetric numeric matrix
#'
#' Parses a matrix file (as produced by MTBseq's Groups step) whose rows may
#' have differing numbers of columns (`read.table(..., fill = TRUE)`), with
#' sample names in the first column (any `_...` suffix stripped) and numeric
#' distances after. The result is mirrored across the diagonal so both
#' triangles are populated, and the diagonal (and any other still-missing
#' cell) is set to `0` - but only if the count of `NA` cells after mirroring
#' exactly matches the diagonal's length; otherwise the matrix isn't
#' actually triangular as expected and [log_abort()] is called.
#'
#' @param matfile Path to the distance matrix file to read.
#' @return A square numeric matrix with sample IDs as both row and column
#'   names, or an empty integer matrix if the file has fewer than 2 lines.
#' @noRd
io_read_distmatrix = function(matfile) {
  x = scan(matfile, what = "", sep = "\n", quiet = T)
  num_cols <- length(x)
  if (num_cols < 2) return(matrix(integer()))
  mat = read.table(matfile, 
                   fill=T, 
                   col.names=rep('', num_cols), 
                   stringsAsFactors = F)
  matnames = mat[, 1]
  mat = apply(mat[, -1, drop = F], 2, as.numeric)
  mat = cbind(mat, rep(NA, nrow(mat)))
  rownames(mat) <- colnames(mat) <- gsub("_.*", "", matnames)
  mat[is.na(mat)] <- (t(mat))[is.na(mat)]
  if (sum(is.na(mat)) == sum(is.na(diag(mat))))
    mat[is.na(mat)] <- 0 else log_abort(step_name = "Comparative analysis/Find clusters")
  return(mat)
}
