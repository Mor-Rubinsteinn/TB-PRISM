# Writing a pairwise distance matrix (as produced by io_read_distmatrix() /
# get_dist_matrix()) to a plain tab-separated file, with sample IDs as both
# row and column labels.
#' Write a pairwise distance matrix to a tab-separated file with sample IDs as row and column labels
#'
#' @param mat A square numeric matrix (as produced by [io_read_distmatrix()]
#'   / `get_dist_matrix()`) with sample IDs as its row names.
#' @param filename Path to write the tab-separated matrix to.
#' @return The path of the file written (see [io_write_tsv()]), invisibly.
#' @noRd
io_write_distmatrix = function(mat, filename) {
  df = data.frame(id = rownames(mat), mat, check.names = FALSE, stringsAsFactors = FALSE)
  io_write_tsv(df, filename = filename, row.names = FALSE, col.names = TRUE)
}
