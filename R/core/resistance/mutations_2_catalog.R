# Getting a table of mutations found in a certain sample. The function compares
# This table to the catalog of mutations and to a data.frame of genomic regions. 
# Each region corresponds to a gene or an upstream region of a gene. It searches
# the regions by the gene name.
# 
#  The output is a table of mutation with the information from the catalog. 
# 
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
