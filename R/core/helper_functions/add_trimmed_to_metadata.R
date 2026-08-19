add_trimmed_to_metadata = function(metadata,
                                   preexist, 
                                   trimmed_pattern) {
  metadata$R1_trimmed = sapply(metadata$ID, function(id) {
    x = preexist[[id]]
    x = x[grep(
      # sub("(?<=[_.])(R?)2(?=[_.])", "\\11", trimmed_pattern, perl = TRUE), 
      sub("2", "1", trimmed_pattern, perl = TRUE), 
      basename(x))]
    normalizePath(x)
  })
  metadata$R2_trimmed = sapply(metadata$ID, function(id) {
    x = preexist[[id]]
    x = x[grep(
      # sub("(?<=[_.])(R?)1(?=[_.])", "\\12", trimmed_pattern, perl = TRUE), 
      sub("1", "2", trimmed_pattern, perl = TRUE), 
      basename(x))]
    normalizePath(x)
  })
  metadata
}
