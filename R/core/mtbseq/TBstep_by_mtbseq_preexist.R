#' Find the earliest MTBseq step whose expected output is missing for some samples
#'
#' Walks `mtbseq_steps` (a subset of the full `MTBseq_steps.tsv` step table,
#' e.g. from `TBbwa` onward) in order and checks, for each step, whether its
#' expected output file(s) already exist. Steps are handled in two ways
#' depending on `file_pattern`: steps whose pattern contains
#' `"<sampleid>_<lib>"` are checked per-sample (one output file expected per
#' sample/library) - the first such step where not every one of `ids` has
#' its output is returned as the resume point. Steps without a per-sample
#' pattern (whole-project outputs like `TBjoin`/`TBamend`/`TBgroups`, whose
#' pattern instead uses `"<nsamples>"`/`"<project>"` placeholders) are
#' checked for existence of any matching file at all - the first missing
#' one is returned.
#'
#' @param mtbseq_dir Path to the project's MTBseq output directory.
#' @param ids Sample/library IDs (as `"<sampleid>_<lib>"` strings) to check
#'   for the per-sample steps.
#' @param mtbseq_steps A `data.frame` of MTBseq steps to check, as read from
#'   `MTBseq_steps.tsv`, with `TBstep`, `dir`, `file_pattern` columns.
#' @return The `TBstep` name of the first step found to be incomplete, or
#'   `NULL` if every step's expected output already exists.
#' @noRd
TBstep_by_mtbseq_preexist = function(mtbseq_dir,
                                     ids,
                                     mtbseq_steps
) {
  for (i in grep("sampleid", mtbseq_steps$file_pattern)) {
    file_pattern = mtbseq_steps$file_pattern[i] |>
      stringr::str_replace("<sampleid>_<lib>", ".*_.*")
    preexist = io_check_preexist(dir = file.path(mtbseq_dir, mtbseq_steps$dir[i]), 
                                 sampleids = ids,  
                                 filename_pattern = file_pattern)
    if (!all(ids %in% preexist)) {
      return(mtbseq_steps$TBstep[i])
    }
  }
  for (i in grep("sampleid", mtbseq_steps$file_pattern, invert = TRUE)) {
    file_pattern <- mtbseq_steps$file_pattern[i] |>
      stringr::str_replace("<nsamples>", as.character(length(ids))) |>
      stringr::str_replace("<project>", ".*")
    preexist = io_check_preexist(dir = file.path(mtbseq_dir, mtbseq_steps$dir[i]), 
                                 sampleids = file_pattern, 
                                 filename_pattern = file_pattern) 
    if (length(preexist) < 1) {
      return(mtbseq_steps$TBstep[i])
    }
  }
  return(NULL)
}



#' Determine which MTBseq step to (re-)run for this batch of samples
#'
#' `step_MTBseq()` needs to know how much of a previous, partially-completed
#' run can be reused. This first checks, per sample, how far each one got
#' through the comparative-analysis-relevant steps only (`i:nrow()`, i.e.
#' skipping the earlier per-sample alignment/refinement steps) - a sample is
#' `TBcomplete` if every one of its remaining incomplete steps is itself an
#' output-only comparative-analysis step (meaning its "incompleteness" is
#' just the project-wide join/group steps, not missing per-sample work).
#' Samples that show `TBlist` as their resume point are re-checked from the
#' very first step, since `TBlist` breaks the earlier
#' comperative_analysis-`"input"`-onward assumption used for the first
#' pass. Finally, the overall resume step is computed across all
#' *not-yet-complete* samples using the full step table.
#'
#' @param metadata Sample metadata with `ID`, `LibNumber` columns.
#' @param mtbseq_steps The full MTBseq step table, as read from
#'   `MTBseq_steps.tsv`, with `TBstep`, `dir`, `file_pattern`,
#'   `comperative_analysis` columns.
#' @param mtbseq_dir Path to the project's MTBseq output directory.
#' @return A list with `TBstep` (the step name to resume from, or `NULL` if
#'   nothing remains to run) and `TBcomplete` (logical vector, one per
#'   `metadata` row, marking samples that need no further per-sample work).
#' @noRd
sample_tbstep = function(metadata,
                         mtbseq_steps,
                         mtbseq_dir
                         ) {
  
  ID_Lib = paste(metadata$ID, metadata$LibNumber, sep = "_")
  mtbseq_steps = mtbseq_steps[mtbseq_steps$TBstep != "TBfull", ]
  
  i = min(which(mtbseq_steps$comperative_analysis == "input"))

  tbsteps = lapply(ID_Lib, function(id)
    TBstep_by_mtbseq_preexist(mtbseq_dir, ids = id, 
                              mtbseq_steps = mtbseq_steps[i:nrow(mtbseq_steps),]))
  no_postab = sapply(tbsteps, function(x) length(x)>0 & "TBlist" %in% x)
  tbsteps[no_postab] = lapply(ID_Lib[no_postab], function(id)
    TBstep_by_mtbseq_preexist(mtbseq_dir, ids = id, 
                              mtbseq_steps = mtbseq_steps))
  TBcomplete = sapply(tbsteps, function(x) 
    all(x %in% mtbseq_steps$TBstep[mtbseq_steps$comperative_analysis == "output"]))
  
  TBstep = TBstep_by_mtbseq_preexist(mtbseq_dir, ids = ID_Lib[!TBcomplete], 
                                     mtbseq_steps = mtbseq_steps)
  return(list(TBstep = TBstep, TBcomplete = TBcomplete))
}
