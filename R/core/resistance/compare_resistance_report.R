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
  x = compare_variants(new_drugmut = new_drugmut, old_drugmut = old_drugmut)
  difflist = c(difflist, x$difflis)
  return(difflist)
}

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

# Checking for variants that appear only in the new or only in the old results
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
  new_drugmut = new_drugmut[new_var %in% old_var, ]
  old_drugmut = old_drugmut[old_var %in% new_var, ]

  new_var = intersect(new_var, old_var)
  old_var = intersect(old_var, new_var)
  old_drugmut = old_drugmut[order(old_var)[rank(new_var)], ]
  return(list(difflis = difflist, new_drugmut= new_drugmut, old_drugmut=old_drugmut))

}

# Checking for cases where one report has NA where the other have something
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

equal_values = function(object1, object2) {
  rownamesdiffstring = "Attributes: < Component “row.names”: Mean relative difference: [0-9+].+ >"
  x = all.equal(object1, object2)
  if (is.logical(x) && x) return(TRUE)
  if (is.character(x)) {
    x  = x[grep(rownamesdiffstring, x, invert = T)]
    return(length(x) ==0 )
  }
  return(FALSE)
}

