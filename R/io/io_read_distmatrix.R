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
