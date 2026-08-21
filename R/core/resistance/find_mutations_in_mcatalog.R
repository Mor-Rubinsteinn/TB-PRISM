# This function takes a vcfR object, which is an object containing the information of 
# a vcf file, which has a list of mutations in a certain genome, relative to a 
# reference genome.
# Here we compare these mutations to a pre-existing catalog of mutations.

# Each mutation has a unique ID. for each mutation identified in a sample, we 
# find its corresponding mutation in the catatlog

# find_mutations_in_mcatalog = function(vcf,
find_mutations_in_mcatalog = function(vcfinfo,
                                      mcatalog, 
                                      res_region, 
                                      h37rv) {
  
  if (is.null(vcfinfo) || nrow(vcfinfo) ==0)
    return(character())

  # Correcting mutations which do not appear in the catalog
  catalog_signature = get_mutation_signature(mcatalog)
  sample_signature = get_mutation_signature(vcfinfo)
  info1 = vcfinfo[sample_signature %in% catalog_signature, ]
  info2 = vcfinfo[!sample_signature %in% catalog_signature, ]
  info2 = correct_vcfinfo(info2, 
                          ignore_signature = catalog_signature, 
                          res_region = res_region, 
                          h37rv)
  vcfinfo = rbind(info1, info2)

  # Chekcing that all variants appear in the databases
  sample_signature = get_mutation_signature(vcfinfo)
  ind = lapply(sample_signature, function(x) which(catalog_signature==x))
  if (sum(sapply(ind ,length)==0) >0) {
    msg = paste(c("The following mutations are not present in the catalog:", 
                  sample_signature[sapply(ind ,length)==0]), collapse = "\n")
    stop(msg)
  }
  if (sum(sapply(ind ,length)>1) >0) {
    msg = paste(c("The following mutations are present more than once in the catalog:", 
                  sample_signature[sapply(ind ,length)>1]), collapse = "\n")
    stop(msg)
  }
  vcfinfo$ID = mcatalog$ID[unlist(ind)]
  return(vcfinfo)
}
  
  