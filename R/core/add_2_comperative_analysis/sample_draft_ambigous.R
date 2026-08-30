#' Record (or update) one sample's ambiguous/uncovered positions for a draft level
#'
#' Creates `draft_ambigous_file` (with the standard `id`/`lib`/`ambig_pos`/
#' `unc_pos` columns) if it doesn't exist yet. Otherwise, removes any
#' pre-existing row(s) for this exact sample (matched on `id` + `lib`) using
#' `head`/`tail` shell commands on a temp file in the same directory (so
#' `file.rename()` doesn't fail with a cross-device-link error), since these
#' files can be too large to comfortably rewrite entirely in R. Then appends
#' a fresh row for the sample, restricting `full_bad_loci`'s positions to
#' just this draft level (via `snppos`, when given) and collapsing
#' consecutive positions into compact `"first:last"` range strings (see
#' [merge_sequential()]) - the intersection with `snppos` is done on the raw
#' positions first, and only the resulting subset is collapsed into ranges,
#' since merging into ranges before intersecting would compare range
#' strings against individual draft positions and never match.
#'
#' @param sampleID A one-row data.frame/list with elements `ID` and
#'   `LibNumber`.
#' @param snppos Optional vector of genomic positions included in this
#'   draft level. If omitted (or empty), `full_bad_loci`'s positions are
#'   used as-is (this is the full-genome level, where every position
#'   "belongs" to the draft).
#' @param draft_ambigous_file Path to this draft level's ambiguous-sites
#'   table.
#' @param full_bad_loci A list with elements `ambig_pos` and `unc_pos`
#'   (full-genome ambiguous and uncovered positions for this sample, as
#'   returned by [sample_bad_loci()]).
#' @param n_cores Number of cores to use when reading the existing
#'   ambiguous-sites table.
#' @return The result of the final [io_write_tsv()] call; called primarily
#'   for its side effect of writing `draft_ambigous_file`.
#' @noRd
sample_draft_ambigous = function(sampleID,
                                 snppos = NULL,
                                 draft_ambigous_file,
                                 full_bad_loci, 
                                 n_cores = 1) {
  
  
  if (!file.exists(draft_ambigous_file)) {
    io_write_tsv(data.frame(id = character(), lib = character(),
                            ambig_pos = character(), unc_pos = character()),
                 filename = draft_ambigous_file)
    
  #----------------------------------------------#
  # checking previous results for this sample in the file of full ambiguous sites
  } else {
    prev_bad_pos = io_read_big_table(draft_ambigous_file, 
                                     n_cores = n_cores, 
                                     select = 1:2, 
                                     colClasses = c(id = "character", lib = "character"))
    ind  = which(paste(prev_bad_pos$id, prev_bad_pos$lib) == paste(sampleID$ID, sampleID$LibNumber))
    
    # removing previous results for this sample from the file of ambigous sites
    for (i in rev(ind)) {
      # tmpfile must live in the same directory as the target file - file.rename()
      # fails with "Invalid cross-device link" if they're on different filesystems.
      tmpfile = file.path(dirname(draft_ambigous_file), "tmpfile.txt")
      cmd1 = paste0("head -", i, " ", shQuote(draft_ambigous_file), " > ", shQuote(tmpfile))
      x = system(cmd1)
      if (x != 0)
        stop(paste("command failed:\n", cmd1))
      if (i < nrow(prev_bad_pos)) {
        cmd2 = paste0("tail -", nrow(prev_bad_pos)-i,
                      " ", shQuote(draft_ambigous_file), " >> ", shQuote(tmpfile))
        x = system(cmd2)
        if (x != 0)
          stop(paste("command failed:\n", cmd2))
      }
      file.rename(tmpfile, draft_ambigous_file)
      prev_bad_pos = prev_bad_pos[-i,]
    }
  }
  #----------------------------------------------#

  # adding new results for this sample to the file of ambigous sites,
  # restricted to positions in this draft level. The intersection with
  # snppos[[draftdir]] is done on the raw (unmerged) positions first, and
  # only the resulting subset is collapsed into "first:last" ranges -
  # merging into ranges before intersecting would compare range strings
  # against individual draft positions and never match.
  
  if (length(snppos) == 0) {
    ambig_in_draft = merge_sequential(full_bad_loci$ambig_pos)
    unc_in_draft = merge_sequential(full_bad_loci$unc_pos)
  } else {
    ambig_in_draft = merge_sequential(intersect(full_bad_loci$ambig_pos, snppos))
    unc_in_draft = merge_sequential(intersect(full_bad_loci$unc_pos, snppos))
  }
  if (length(ambig_in_draft) ==0) ambig_in_draft=0
  if (length(unc_in_draft) ==0) unc_in_draft=0
  
  io_write_tsv(df = data.frame(id = sampleID$ID, lib = sampleID$LibNumber,
                             ambig_pos = paste(ambig_in_draft, collapse= ","),
                             unc_pos = paste(unc_in_draft, collapse= ",")),
              filename = draft_ambigous_file, append = TRUE, quote = F, 
              col.names = F)
}
