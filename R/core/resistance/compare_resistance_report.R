#' Compare a newly-computed resistance report to a previous one for a sample
#'
#' Used by `resolve_resistance_updates()` to decide whether a sample's
#' freshly-computed resistance result should overwrite the one already on
#' file in the shared results archive. Both `old_res` and `new_res` are the
#' per-drug lists produced by [get_resistance()] (or read back with
#' `io_read_resistance()`): named by drug, each element a list with
#' `$summary` (free text) and `$mutations` (a mutation table, or `NULL`).
#'
#' Comparison proceeds from coarse to fine: drug names present/absent, then
#' (for drugs present in both) each drug's summary text, then its mutation
#' table - ignoring coverage/frequency columns, which are expected to differ
#' between sequencing runs of the same sample.
#'
#' @param old_res Previous resistance result (named list by drug).
#' @param new_res Newly-computed resistance result (named list by drug).
#' @return A character vector of human-readable difference descriptions, one
#'   block per drug that differs (empty if the two reports are equivalent).
#' @noRd
compare_resistance_report = function(old_res, new_res) {
  if (equal_values(old_res, new_res)) return(character())

  # Check drug names
  difflist = compare_drug_name(new_res, old_res)

  drugnames = intersect(names(new_res), names(old_res))
  new_res = new_res[drugnames]
  old_res = old_res[drugnames]

  if (equal_values(old_res, new_res)) return(difflist)

  for (drug in names(new_res)) {
    dnew_res = new_res[[drug]]
    dold_res = old_res[[drug]]
    if (equal_values(dnew_res, dold_res)) next

    # Comparing drug summary
    drug_difflist = compare_summary(dnew_res=dnew_res, dold_res=dold_res)
    
    # Comparing drug mutations
    drug_difflist = c(drug_difflist,
                      check_NA(drug = drug, 
                               new_drugmut = dnew_res$mutations, 
                               old_drugmut = dold_res$mutations))
    
    drug_difflist = c(drug_difflist,
                      compare_mutations(dnew_res=dnew_res, dold_res=dold_res))
    if (length(drug_difflist) > 0) {
      drug_difflist = paste(c(paste0(drug, ":"), drug_difflist), collapse = "\n")
    }
    difflist = c(difflist, drug_difflist)
  }
  return(difflist)
}

#' Compare the mutation tables of one drug between two resistance results
#'
#' Ignores coverage-depth and allele-frequency columns (`Cov`/`Freq`), which
#' are expected to vary between sequencing runs even for the same sample and
#' the same underlying mutations.
#'
#' @param dnew_res The new resistance result for one drug (a list with
#'   `$mutations`, as produced by [get_resistance()]).
#' @param dold_res The previous resistance result for the same drug.
#' @return A character vector of difference descriptions (empty if the
#'   mutation tables are equivalent once `Cov`/`Freq` are ignored).
#' @noRd
compare_mutations = function(dnew_res, dold_res) {
  new_drugmut = dnew_res$mutations
  old_drugmut = dold_res$mutations

  # Checking for cases where one report has no mutations
  #  where the other have something
  difflist = check_empty(old_drugmut = old_drugmut, new_drugmut = new_drugmut)

  mutnames = intersect(names(new_drugmut), names(old_drugmut))
  new_drugmut = new_drugmut[mutnames]
  old_drugmut = old_drugmut[mutnames]

  # # Ignoring coverage depth and allele frequency, which are different
  # from one sequencing run to another
  new_drugmut = new_drugmut[grep("^(Cov|Freq)", names(new_drugmut),
                                 ignore.case = T, invert = T)]
  old_drugmut = old_drugmut[grep("^(Cov|Freq)", names(old_drugmut),
                                 ignore.case = T, invert = T)]
  if (equal_values(new_drugmut, old_drugmut))
    return(difflist)

  # Checking for variants that appear only in the new or only in the old results
  difflist = c(difflist, compare_variants(new_drugmut = new_drugmut, old_drugmut = old_drugmut))
  return(difflist)
}

#' Report cases where one drug-mutation table has rows and the other doesn't
#'
#' @param new_drugmut The new mutation table for a drug (possibly zero-row).
#' @param old_drugmut The previous mutation table for the same drug
#'   (possibly zero-row).
#' @return `"both empty"` if both are empty, `NULL` if both are non-empty
#'   (nothing to report here - cell-by-cell differences are reported
#'   elsewhere), or a message naming the gene/substitution/confidence found
#'   on the non-empty side.
#' @noRd
check_empty = function(new_drugmut, old_drugmut) {
  if (length(new_drugmut) ==0) {
    if (length(old_drugmut) == 0) {
      return("both empty")
    } else {
      msg = paste("Old results:", old_drugmut$Gene,
                  old_drugmut$Subst, old_drugmut$`Resistance confidence`)
      msg = paste(c(msg, "New resuts: no mutations"), collapse = "\n")
      return(msg)
    }
  } else {
    if (length(old_drugmut) == 0) {
      msg = paste("New results:", new_drugmut$Gene,
                  new_drugmut$Subst, new_drugmut$`Resistance confidence`)
      msg = paste(c("Old resuts: no mutations", msg), collapse = "\n")
      return(msg)
    }
  }
  return(NULL)
}

#' Find gene/substitution combinations unique to one side of a comparison
#'
#' Builds a `"Gene Subst"` identifier for every row of each table and reports
#' which identifiers appear only in the new results and which appear only in
#' the old results.
#'
#' @param new_drugmut The new mutation table for a drug.
#' @param old_drugmut The previous mutation table for the same drug.
#' @return A character vector with up to two messages (new-only variants,
#'   old-only variants); empty if the two tables cover the same variants.
#' @noRd
compare_variants = function(new_drugmut, old_drugmut) {
  difflist = c()
  new_var = paste(new_drugmut$Gene, new_drugmut$Subst)
  old_var = paste(old_drugmut$Gene, old_drugmut$Subst)
  new_only = setdiff(new_var, old_var)
  if (length(new_only) >0)
    difflist = c(difflist,  paste("Mutations:", paste(new_only, collapse = ","),
                                  "appear in the new results, but not in the previous results."))
  old_only = setdiff(old_var, new_var)
  if (length(old_only) > 0)
    difflist = c(difflist,  paste("Mutations:", paste(old_only, collapse = ","),
                                  "appear in the previous results, but not in the new results."))
  return(difflist)
}

#' Report cells that are `NA` on one side and a real value on the other
#'
#' Cell-by-cell comparison of a drug's new and old mutation tables, looking
#' specifically for positions that became (or stopped being) `NA`. Only
#' meaningful when both tables have rows for at least one variant - if either
#' side has zero mutations, [check_empty()] already reports that difference,
#' so this returns immediately.
#'
#' @param drug Drug name/code, used only to label the resulting messages.
#' @param new_drugmut The new mutation table for `drug`.
#' @param old_drugmut The previous mutation table for `drug`.
#' @return A character vector of `"<drug>: <column>: new results: ...; old
#'   results: ..."` messages, one per cell that is `NA` on exactly one side
#'   (empty if none).
#' @noRd
check_NA = function(drug, new_drugmut, old_drugmut) {
  # Nothing to compare cell-by-cell when either side has no mutations at
  # all (the common case) - compare_mutations()'s own check_empty() already
  # reports the "one side has mutations, the other doesn't" difference.
  if (is.null(new_drugmut) || is.null(old_drugmut) ||
      nrow(new_drugmut) == 0 || nrow(old_drugmut) == 0)
    return(character())

  difflist = character()
  newna = apply(which(is.na(new_drugmut), arr.ind = T), 1, paste, collapse = " ")
  oldna = apply(which(is.na(old_drugmut), arr.ind = T), 1, paste, collapse = " ")
  if (any(!(newna %in% oldna))) {
    newna_only = setdiff(newna, oldna)
    newna_only = lapply(strsplit(newna_only, split = " "), as.numeric)
    for (i in seq_len(length(newna_only))) {
      d = old_drugmut[newna_only[[i]][1], newna_only[[i]][2]]
      if (!d %in% c("", "NA"))
        difflist = c(difflist,  paste(drug, ": ", colnames(new_drugmut)[newna_only[[i]][2]],
                                      ": new results: NA; old_results: ", d, sep = ""))
    }
  }
  if (any(!(oldna %in% newna))) {
    oldna_only = setdiff(oldna, newna)
    oldna_only = lapply(strsplit(oldna_only, split = " "), as.numeric)
    for (i in seq_len(length(oldna_only))) {
      d = new_drugmut[oldna_only[[i]][1], oldna_only[[i]][2]]
      if (!d %in% c("", "NA"))
        difflist = c(difflist,  paste(drug, ": ", colnames(old_drugmut)[oldna_only[[i]][2]],
                                      ": new_results: ", d, "; old results: NA", sep = ""))
    }
  }
  return(difflist)
}

#' Report drugs present in one resistance result but not the other
#'
#' @param new_res The new resistance result (named list by drug).
#' @param old_res The previous resistance result (named list by drug).
#' @return A character vector with up to two messages (drugs new-only, drugs
#'   old-only); empty if both results cover the same set of drugs.
#' @noRd
compare_drug_name = function(new_res, old_res) {
  difflist = character()
  new_names = check_drug_names(new_res)
  old_names = check_drug_names(old_res)

  if (!all(new_names %in% old_names))
    difflist = c(difflist,
                 paste(c("The following drugs appear in the new resistace report",
                         "and not in the old resistance report",
                         setdiff(new_names, old_names))))
  if (!all(old_names %in% new_names))
    difflist = c(difflist,
                 paste(c("The following drugs appear in the new resistace report",
                         "and not in the old resistance report",
                         setdiff(old_names, new_names))))
  return(difflist)
}

#' Get the drug names of a resistance result, erroring on duplicates
#'
#' @param res A resistance result (named list by drug).
#' @return The names of `res`.
#' @noRd
check_drug_names = function(res) {
  resname = names(res)
  if (sum(duplicated(resname)) > 0) {
    dupname = unique(resname[duplicated(resname)])
    dupname = paste(dupname, collapse = ", ")
    m = paste("Drugs", dupname, "appear more than once")
    stop(m)
  }
  return(resname)
}

#' Compare the free-text resistance summary of a drug between two reports
#'
#' Before comparing, normalizes a couple of wordings that changed between
#' report versions (`"Mutation/s"` -> `"Mutation"`, `"confering"` ->
#' `"conferring"`) so that older reports don't spuriously show up as
#' different from newly-generated ones.
#'
#' @param dnew_res The new resistance result for one drug (a list with
#'   `$summary`).
#' @param dold_res The previous resistance result for the same drug.
#' @return `NULL` if the summaries are equivalent, otherwise a message
#'   showing both values.
#' @noRd
compare_summary = function(dnew_res, dold_res) {
  new_summmary = dnew_res$summary
  old_summmary = dold_res$summary
  if (is.na(new_summmary) && is.na(old_summmary)) return(NULL)
  if (xor(is.na(new_summmary), is.na(old_summmary))) {
    if (is.na(new_summmary))
      return(paste0("New results: NA; old results: ", old_summmary))
    else
      return(paste0("New results: ", new_summmary, "; old results: NA"))
    
  }
    
  old_summmary = gsub("Mutation/s", "Mutation", old_summmary)
  old_summmary = gsub("confering", "conferring", old_summmary)
  if (new_summmary != old_summmary) {
   return(paste0("New results: ", new_summmary, "; old results: ", old_summmary))
  } else return(NULL)
}

#' Check whether two R objects are equal, ignoring row-name-only differences
#'
#' Wraps [base::all.equal()]: treats a `TRUE` result as equal, and also
#' treats a purely-row-names-differ report (typical when one data.frame has
#' been re-indexed but holds the same data) as equal, since that carries no
#' real information for resistance-report comparison purposes.
#'
#' @param object1 First object to compare.
#' @param object2 Second object to compare.
#' @return `TRUE` if equal (or only differing by row names), `FALSE`
#'   otherwise.
#' @noRd
equal_values = function(object1, object2) {
  # all.equal()'s own diff message genuinely uses curly quotes (Unicode
  # left/right double quotation marks) around 'row.names' - this must
  # match that literal output, so it's written with \u escapes rather
  # than raw Unicode to keep this file portable/ASCII-only (R CMD check
  # flags non-ASCII source), without silently breaking the match by
  # simplifying to ASCII quotes.
  rownamesdiffstring = "Attributes: < Component \u201crow.names\u201d: Mean relative difference: [0-9+].+ >"
  x = all.equal(object1, object2)
  if (is.logical(x) && x) return(TRUE)
  if (is.character(x)) {
    x  = x[grep(rownamesdiffstring, x, invert = T)]
    return(length(x) ==0 )
  }
  return(FALSE)
}

