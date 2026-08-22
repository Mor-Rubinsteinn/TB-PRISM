# Writing a pairwise distance matrix (as produced by io_read_distmatrix() /
# get_dist_matrix()) to a plain tab-separated file, with sample IDs as both
# row and column labels.
io_write_distmatrix = function(mat, filename) {
  df = data.frame(id = rownames(mat), mat, check.names = FALSE, stringsAsFactors = FALSE)
  io_write_tsv(df, filename = filename, row.names = FALSE, col.names = TRUE)
}
