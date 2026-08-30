#' Parse a previously-written resistance report back into its per-drug structure
#'
#' Reads a resistance report file (as written by [io_write_res_report()])
#' back into the same per-drug list shape used elsewhere in the resistance
#' pipeline, so a prior run's report can be compared against a freshly
#' computed one (see `compare_resistance_report()`). For each drug, locates
#' its section by matching either the drug's short name or its full name
#' (from `druglist`) against the report's lines - falling back to a
#' fuzzy single-match search via `grep()` if an exact line match isn't
#' found - then reads the summary line immediately after the header and, if
#' present, the mutation table up to the next blank line (used as a section
#' separator).
#'
#' @param filename Path to the resistance report file to parse.
#' @param druglist Named list mapping each drug's short code to its full
#'   display name, used both to identify each drug's section in the report
#'   text and to name the returned list.
#' @return A named list, one element per drug in `druglist`, each a list
#'   with `$summary` (character; `"No Data"` if the drug's section wasn't
#'   found) and `$mutations` (a data frame of mutations, or `NULL` if none
#'   were reported).
#' @noRd
io_read_resistance = function(filename, druglist) {
  colClasses = rep("character", 12)
  colClasses[c(1, 7:8)] = "numeric"
  restext = scan(filename, what = "", sep = "\n", quiet = T, blank.lines.skip = F)
  restext = gsub("\t+$", "", restext)
  blankline = which(restext == "")
  if (length(blankline) == 0)
    blankline = sapply(names(druglist), function(drug)
      which(restext==drug | restext == druglist[[drug]]))
  resistance = lapply(names(druglist), function(drug) {
    drugline = which(restext == drug | restext == druglist[[drug]])
    if (length(drugline) ==0) {
      a = lapply(restext, function(x)
        c(
          grep(x, drug, ignore.case = T),
          grep(x, druglist[[drug]], ignore.case = T)
          ))
      drugline = which(sapply(a, length) == 1 & restext != "")
    }
    if (length(drugline) == 0)
      return(list(mutations = NULL,
                  summary = "No Data"))

    drugsummary = restext[drugline +1]
    endline = min(blankline[blankline >drugline]-1, length(restext))
    if (endline < drugline + 3) drugmut = NULL else {
      drugmut = io_read_table(filename = filename,
                              skip = drugline+1,
                              nrows = endline-drugline-2)
    }
    return(list(mutations = drugmut, summary = drugsummary))
  })
  names(resistance) = names(druglist)
  return(resistance)
}
