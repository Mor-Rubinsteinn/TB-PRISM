#' Attach catalog resistance information to a sample's found mutations
#'
#' Given a table of mutations found in a sample (each already carrying a
#' catalog mutation `ID`, e.g. from [find_mutations_in_mcatalog()]), looks
#' up each mutation's `variant` string from `mcatalog`'s `INFO` field, then
#' pulls in that variant's full catalog row (confidence grades, gene, etc.)
#' from `vcatalog`. Also computes each mutation's position relative to its
#' gene (`gene_pos`, via [get_gene_pos()]) and the affected codon number
#' (`codon_number`, via [get_codon_number()]).
#'
#' Every mutation's `variant` is expected to already exist in `vcatalog` at
#' this point; if not, this errors naming the offending variant(s), since
#' that indicates the mutation catalog is out of date with the
#' variant-calling results.
#'
#' @param mut_table This sample's found mutations, with an `ID` column
#'   matching entries in `mcatalog`.
#' @param mcatalog The mutation catalog (`ID` -> `INFO` containing
#'   `graded_variant=<variant>`).
#' @param vcatalog The variant catalog (one row per variant, with
#'   confidence grades and other resistance information).
#' @param res_region Resistance-region coordinate table, used to compute
#'   `gene_pos`.
#' @return `vcatalog` rows for each of `mut_table`'s mutations (in
#'   `mut_table`'s row order), with `COV`/`FREQ`/`POS`/`REF`/`ALT`
#'   overridden from `mut_table`, plus added `gene_pos` and `codon_number`
#'   columns.
#' @noRd
mutations_2_catalog = function(mut_table,
                               mcatalog,
                               vcatalog,
                               res_region) {
  mut_table$variant = sapply(mut_table$ID, function(x) {
    mcatalog$INFO[mcatalog$ID == x] |>
      stringr::str_replace("graded_variant=", "") |>
      stringr::str_replace(";ID=.*", "")
  })
  mut_table = mut_table_uniform_names(mut_table)
    
  ind = sapply(mut_table$variant, function(v)
    which(vcatalog$variant == v)[1])
  # which(...)[1] is NA when a variant isn't in the catalog at all, and
  # indexing a data.frame with a NA row index silently produces an all-NA
  # row rather than an error - failing loudly here, naming the variant(s)
  # involved, is far more useful than corrupting a sample's resistance
  # grading with unexplained NAs.
  if (any(is.na(ind)))
    stop("The following variant(s) were not found in the mutation catalog: ",
        paste(unique(mut_table$variant[is.na(ind)]), collapse = ", "),
        ". This usually means the mutation catalog is out of date with the ",
        "variant-calling results.")
  res = vcatalog[ind, ]
  for (n in c("COV", "FREQ", "POS", "REF", "ALT")) {
    x  = mut_table[[n]]
    numx = suppressWarnings(as.numeric(x))
    if (any(is.na(numx)))
      res[[n]] = x else 
        res[[n]] = numx
  }
  
  res$gene_pos = sapply(seq_len(nrow(res)), function(i) {
    region_line = find_in_region(gene = res$Gene[i], 
                                 pos = mut_table$POS[i], 
                                 region = res_region)
    get_gene_pos(mut_table$POS[i], 
                 mut_table$REF[i], 
                 mut_table$ALT[i], 
                 res_region[region_line,])
    
  })
  
  res$codon_number = sapply(seq_len(nrow(res)), function(i)
    get_codon_number(res$gene_pos[i], res$Gene[i]))
  return(res)
}
