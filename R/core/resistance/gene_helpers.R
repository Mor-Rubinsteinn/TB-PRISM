
add_gene_info = function(sample_mutations) {
  sample_mutations = add_missing_genes(sample_mutations)
  return(sample_mutations)
}


add_missing_genes = function(mutation_table) {
  missing_gene = grep("[A-Za-z]", mutation_table$gene, invert = T)
  mutation_table$gene[missing_gene] = 
    gsub("_.*", "", mutation_table$variant[missing_gene])
  return(mutation_table)
}


# This function is for searching inside a data.frame of genomic regions. 
# Each region correspods to a gene or an upstream region of a gene. It searches
# the regions by the gene name. If gene name is not found, the function will
# search by genomic position. It returns the row in the data.frame that matches. 
# If nothing is found, and must = TRUE there will be an error.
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

# Getting a genomic position and alleles of a variant,
# and a table containing gene coordinates and reading frame for the relevant gene.
# Returning the position of the variant relative to the gene start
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

# Getting a gene name,
# position of the variant relative to the gene start, 
# gene coordinates for genes assocaiated with resistace.
# Returning the codon number which is affected by the variant.
get_codon_number = function(gene_pos, gene) {
  if (gene %in% c("rrs", "rrl")) return(NA)
  if (gene_pos <1) return(NA)
  return(ceiling(gene_pos/3))
}
