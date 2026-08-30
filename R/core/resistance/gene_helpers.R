
#' Fill in missing gene information for a mutation table
#'
#' Thin wrapper around [add_missing_genes()].
#'
#' @param sample_mutations A mutation table with `gene` and `variant`
#'   columns.
#' @return `sample_mutations` with any blank `gene` values filled in.
#' @noRd
add_gene_info = function(sample_mutations) {
  sample_mutations = add_missing_genes(sample_mutations)
  return(sample_mutations)
}


#' Fill in blank gene names by parsing them out of the variant string
#'
#' A row's `gene` value counts as "missing" if it contains no letters (e.g.
#' `""` or `NA`). For those rows, the gene name is taken as the part of
#' `variant` before the first underscore (variant strings are of the form
#' `"<gene>_<change>"`, e.g. `"rpoB_p.Ser441Leu"`).
#'
#' @param mutation_table A mutation table with `gene` and `variant` columns.
#' @return `mutation_table` with blank `gene` entries filled in.
#' @noRd
add_missing_genes = function(mutation_table) {
  missing_gene = grep("[A-Za-z]", mutation_table$gene, invert = T)
  mutation_table$gene[missing_gene] = 
    gsub("_.*", "", mutation_table$variant[missing_gene])
  return(mutation_table)
}


#' Find the row(s) of a resistance-region table matching a gene or position
#'
#' Searches `region` (a table where each row is a gene or a gene's upstream
#' region) first by `gene` name (`GeneName`, falling back to `GeneID`); if
#' `gene` isn't found there, falls back to searching by genomic position,
#' returning any region whose `From`/`To` span overlaps `pos`.
#'
#' @param gene Gene name or ID to search for (may be `""` to search by
#'   position only).
#' @param pos Genomic position(s) to search for, used only when `gene`
#'   isn't found in `region`.
#' @param region A resistance-region coordinate table with `GeneName`,
#'   `GeneID`, `From`, `To` columns.
#' @param must If `TRUE` (default), error when nothing matches; if `FALSE`,
#'   return an empty index.
#' @return Integer index/indices into `region` for the matching row(s) (a
#'   single index when matched by name, possibly several when matched by
#'   position); empty integer vector if nothing matches and `must = FALSE`.
#' @noRd
find_in_region = function(gene = "",
                              pos = 0,
                              region,
                              must = TRUE) {
  i = integer()
  if (gene %in% region$GeneName) {
    i = which(region$GeneName == gene)[1]
  } else {
    if (gene %in% region$GeneID) {
      i = which(region$GeneID == gene)[1]
    } else {
      pos = as.numeric(pos)
      i = which(region$From <= max(pos) & region$To >= min(pos))
    }
  }
  if (length(i) == 0 & must) {
    stop(paste("Could not find gene", gene, "or position", pos, "in region list"))
  }
  return(i)
}
# Getting a genomic position, gene name and alleles of a variant,
# and a table containing gene coordinates for genes 
# assocaiated with resistace.
# Returning the position of the variant relative to the gene start
# get_gene_pos = function(pos, gene, ref, alt, res_region) {
#   pos = as.numeric(pos)
#   if (gene %in% res_region$GeneName) {
#     i = which(res_region$GeneName == gene)[1]
#   } else {
#     if (gene %in% res_region$GeneID) {
#       i = which(res_region$GeneID == gene)[1]
#     } else 
#       i = which(res_region$From <= pos & res_region$To >= pos)
#   } 
#   if (length(i) ==0 || is.na(i)) return(NA)
#   if (res_region$Frame[i] > 0) {
#     pos = pos - res_region$From[i] +1
#     if (nchar(ref) > nchar(alt) & pos <= 1)
#       pos = pos + nchar(ref)
#   } else {
#     pos = res_region$To[i] -pos  +1
#     if (nchar(ref) < nchar(alt))
#       pos = pos-(nchar(alt)-nchar(ref)) else {
#         if (nchar(ref) > nchar(alt) & pos >=1)
#           pos = max(1, pos - nchar(ref)+1)
#       }
#   }
#   if (pos <= 0) pos = pos -1
#   return(pos)
# }
# 

#' Convert a genomic position to a position relative to its gene's start
#'
#' Accounts for the gene's reading frame (`gene_info$Frame`): for a
#' plus-strand gene, position is measured forward from `From`; for a
#' minus-strand gene, backward from `To` (i.e. the gene's coordinates run in
#' the opposite direction to genomic coordinates). Deletions (`ref` longer
#' than `alt`) get a small position adjustment so the reported position
#' lands on the base that is actually deleted, rather than the base
#' preceding it.
#'
#' @param pos Genomic position of the variant.
#' @param ref Reference allele.
#' @param alt Alternative allele.
#' @param gene_info A single row of the resistance-region table (with
#'   `From`, `To`, `Frame`) for the gene `pos` falls in.
#' @return The position of the variant relative to the gene's start (1-based;
#'   may be `<= 0` for positions upstream of the gene).
#' @noRd
get_gene_pos = function(pos, ref, alt, gene_info) {
  pos = as.numeric(pos)
  if (gene_info$Frame > 0) {
    pos = pos - gene_info$From +1
    if (nchar(ref) > nchar(alt) & pos <= 1)
      pos = pos + nchar(ref)
    if (pos <= 0) pos = pos -1
  } else {
    pos = gene_info$To -pos +1
    if (pos <= 0) pos = pos -2
  if (nchar(ref) < nchar(alt))
      pos = pos-(nchar(alt)-nchar(ref)) else {
        if (nchar(ref) > nchar(alt) & pos >=1)
          pos = max(1, pos - nchar(ref)+1)
      }
  }
  return(pos)
}

#' Convert a within-gene position to the codon number it falls in
#'
#' `rrs`/`rrl` are ribosomal RNA genes (not protein-coding), so they have no
#' codons and always return `NA`. A non-positive `gene_pos` (upstream of the
#' gene) also has no codon.
#'
#' @param gene_pos Position relative to the gene's start (as from
#'   [get_gene_pos()]).
#' @param gene Gene name.
#' @return The 1-based codon number, or `NA` if not applicable.
#' @noRd
get_codon_number = function(gene_pos, gene) {
  if (gene %in% c("rrs", "rrl")) return(NA)
  if (gene_pos <1) return(NA)
  return(ceiling(gene_pos/3))
}
