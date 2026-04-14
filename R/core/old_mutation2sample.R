# This function takes a vcfR object, which is an object containing the information of 
# a vcf file, which has a list of mutations in a certain genome, relative to a 
# reference genome.
# Here we compare these mutations to a pre-existing catalog of mutations.

# Each mutation has a unique ID. for each mutation identified in a sample, we 
# find its corresponding line in the catatlog

find_mutations_in_mcatalog = function(vcf, mcatalog, res_region) {
  # Parcing vcf "fix" part
  vcfinfo = parse_vcfinfo(vcf)
  if (is.null(vcfinfo) || nrow(vcfinfo) ==0) {
    x = catalog_m[0, names(catalog_m) != "INFO"]
    x = cbind(x, data.frame(COV = numeric(), FREQ = numeric(), variant = character()))
    return(x)
  }
  
  # Correcting mutations which do not appear in the catalog
  catalog_signature = get_mutation_signature(catalog_m)
  sample_signature = get_mutation_signature(vcfinfo)
  info1 = vcfinfo[sample_signature %in% catalog_signature, ]
  info2 = vcfinfo[!sample_signature %in% catalog_signature, ]
  info2 = correct_vcfinfo(info2, ignore_signature = catalog_signature, 
                            res_region = res_region)
  vcfinfo = rbind(info1, info2)
  
  # Checking that after splitting multi-allels and consecutive codons, 
  # the frequency and coverage are legit
  vcfinfo = check_cov_freq(vcfinfo)
  
  # A 62 bases deletion sometimes appear inside a repeat region near the 3' end of 
  # fbiC. 
  # This mutation is real. In fact, as I observed, in isolates that have 
  # the mutation it is present in only part of the reads, but the reads that 'lack' 
  # this deletion do not cover the whole repeat region. Therefore the existence of 
  # reads without the deletion is the artifact. Nevertheless, this mutation is not 
  # Predicted to affect the gene sequence, so it is ignored.
  vcfinfo = correct_fbiC_Ala855fs_freq(vcfinfo)
  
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
  ind = unlist(ind)
  sample_mutations = catalog_m[ind,]
  sample_mutations = cbind(sample_mutations, vcfinfo[c("COV", "FREQ")])
  
  # Parsing the mutation id and variant id
  sample_mutations = mutations_id_variant(sample_mutations) 
  
  sample_mutations = add_gene_info(sample_mutations)
  
  return(sample_mutations)
}
