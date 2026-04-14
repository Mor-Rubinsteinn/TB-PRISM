io_update_cluster = function(group,
                             filename) {
  if (!dir.exists(dirname(filename)))
    dir.create(dirname(filename), recursive = T)
  io_write_tsv(group, filename = filename)
  filename_w_date <- filename |>
    stringr::str_replace("\\.tab$", paste0(as.character(Sys.Date()), ".tab"))
  io_write_tsv(group, filename = filename_w_date)
}