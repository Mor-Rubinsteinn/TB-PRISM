# Getting the summary of results of kraken2 of a certain run, and all previous
# kraken2 results. Checking if there are common samples, and if so, how similar
# are their results.
# Returning a named list of the samples that already appear in the table of all
# previous kraken results. The sample names are the names of the list, and the
# content for each sample is a string detailing the difference between current and
# previous results.
compare_kraken_results = function(kraken,
                                  all_kraken,
                                  kraken_compare_cutoffs) {

  New_results_msg =
    "No previous results."
  same_results_msg =
    "The previous results are the same as the present one."
  similar_results_msg =
    paste("The previous results are from dir,",
          "\nand they are similar to the present one.")
  different_results_msg =
    paste("The previous results are from dir,",
          "\nand they are the different from the present one.")

  id_in_all = kraken$SampleID %in% all_kraken$SampleID
  if (all(!id_in_all)) return(NULL)
  kraken_compare = lapply(kraken$SampleID[id_in_all], function(id) {

    id_kraken = kraken[kraken$SampleID == id, ] |>
      df_numeric()
    id_kraken_inall = all_kraken[all_kraken$SampleID == id, names(kraken)] |>
      df_numeric()
    id_diff = get_kraken_diff(id_kraken,
                              id_kraken_inall)

    if (nrow(id_diff) ==0)
      msg = same_results_msg else {
      if (is_similar(id_diff, kraken_compare_cutoffs))
        msg = similar_results_msg else
        msg = different_results_msg
    }

    msg = gsub("dir", all_kraken[all_kraken$SampleID == id, "dir"], msg)
    msg = paste0(id, ": ", msg)
    return(list(msg = msg, diff_table = id_diff))
  })
  names(kraken_compare) = kraken$SampleID[id_in_all]
  logger::log_info("Kraken results already found for the following samples:")
  for (x in kraken_compare) {
    logger::log_info(x$msg)
    if (nrow(x$diff_table) > 0)
      logger::log_info(diff_table2msg(x$diff_table))
    logger::log_info("\n")
  }

  return(kraken_compare)
}

# Converting columns in a data.frame, which can be converted into numeric to numeric values
df_numeric = function(df) {
  df |>
  dplyr::mutate(
    dplyr::across(
      dplyr::everything(),
      function(x) {
        x_num <- suppressWarnings(as.numeric(x))
        if (all(is.na(x_num) == is.na(x))) x_num else x
      }
    )
  )
}

# Getting a table of all differences between 2 rows of a kraken summary table.
get_kraken_diff = function(id_kraken,
                           id_kraken_inall) {
  # Ignoring the directory category when comparing two results
  id_kraken = id_kraken[grep("^dir", names(id_kraken), ignore.case = T, invert = T)]
  id_kraken_inall = id_kraken_inall[grep("^dir", names(id_kraken_inall), ignore.case = T, invert = T)]
  x = id_kraken == id_kraken_inall
  differences_table = data.frame(unlist(id_kraken_inall[!x]),
                                 unlist(id_kraken[!x]))
  rownames(differences_table) = names(id_kraken)[!x]
  colnames(differences_table) = c("Previous run", "This run")
  return(differences_table)
}

# Often, for different versions of the database,
# or different analysis runs of the same sequncing,
# there maybe slight differences in the kraken2 results.
# These cases may still be considered as similar results.
# The differences are usually in the annotations that get few
# reads assigned to them, or there maybe small differences in the
# percentages of reads assigned to a taxon.

is_similar = function(diff_table, kraken_compare_cutoffs) {
  # Ignoring different annotations,
  # when the percentage of reads for these annotation are
  # bellow cutoff
  if (length(kraken_compare_cutoffs) == 0)
    return(nrow(diff_table) == 0)

  # Rows in diff_table referring to percentage difference
  p = !(diff_table$`This run` |>
          as.numeric() |>
          suppressWarnings() |>
          is.na())
  if (sum(p) == 0)
    return(nrow(diff_table) == 0)

  # ptable = apply(diff_table[p, ], 2, as.numeric, simplify = F)
  # rownames(ptable) = rownames(diff_table)[p]
  ptable = diff_table[p, ]
  for (i in names(ptable)) ptable[[i]] = as.numeric(ptable[[i]])

  # Ignoring annotations with percentage of reads smaller than cutoff
  if ("max_percentge" %in% names(kraken_compare_cutoffs)) {
    max_p = kraken_compare_cutoffs$max_percentge
    x = apply(ptable < max_p, 1, all)
    if (any(x)) {
      ind = which(p)[x]
      ptable = ptable[!x,]
      ignore = gsub(" *(p|P)ercentage.*", "", rownames(diff_table)[ind])
      x = sapply(ignore, function(x) grep(x, rownames(diff_table)))
      diff_table = diff_table[-unlist(x), ]
      if (nrow(diff_table) == 0) return(TRUE)
    }
  }

  # Ignoring differences in percentage of reads smaller than cutoff
  if ("percentage_diff" %in% names(kraken_compare_cutoffs)) {
    pdiff = kraken_compare_cutoffs$percentage_diff
    x = abs(ptable[, 1] - ptable[, 2]) < pdiff
    if (any(x)) {
      ignore = rownames(ptable)[x]
      ptable = ptable[!x,]
      diff_table = diff_table[!rownames(diff_table) %in% ignore, ]
      if (nrow(diff_table) == 0) return(TRUE)
    }
  }
  return(nrow(diff_table) == 0)
}

# Transforming a data.frame of differences into text
diff_table2msg = function(diff_table) {
  diff_table = data.frame(rownames(diff_table), diff_table, check.names = F)
  names(diff_table)[1] = ""
  # Keeping a similar position for all text in the same column
  for(i in seq_len(length(diff_table))) {
    mn = max(nchar(c(names(diff_table)[i], diff_table[[i]])))
    diff_table[[i]] = paste0(diff_table[[i]], strrep(" ", mn-nchar(diff_table[[i]])))
    names(diff_table)[i] = paste0(names(diff_table)[i], strrep(" ", mn-nchar(names(diff_table)[i])))
  }
  msg = paste(c(paste(colnames(diff_table), collapse = "\t"),
                apply(diff_table, 1, paste, collapse = "\t")),
              collapse = "\n")
  msg
}
