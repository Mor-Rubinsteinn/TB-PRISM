# In the previous step, the pipeline took the realigned GATK bam file crated by MTBseq, 
# compared it to the reference genome in resistance relevant genomic regions only,
# and identified mutations in resistance relevant genomic regions, that were are not 
# included in the catalog of mutations. It next annotated them with SNPeff. 
# The output of that step was an annotated vcf files.

# This function finds new mutations to add to the catalog. The catalog contains 
# variants, where each variant has a certain effect on the relevant gene, and a
# confidence grade assigned to it. An example of a variant is rpoB Ser441Leu. 
# There may be several mutations leading to the same variant. 
# 
# Each mutation has a 'signature' which is composed of the genomic position, 
# The reference allele and the alternative allele. These signatures are used to
# identify mutations.
# The ignore_signature argument conatains a list of mutation signatures. A mutation
# in the vcf file which signature is in ignore_signature is filtered out.

find_new_mutations = function(vcf,
                              ignore_signature = character(),
                              vcatalog,
                              LoF,
                              res_region, 
                              drugs = character(), 
                              h37rv) {
  
  vcfinfo = parse_annotated_vcfinfo(vcf, 
                                    res_region,
                                    ignore_signature = ignore_signature, 
                                    h37rv)
  if (is.null(vcfinfo) || nrow(vcfinfo) ==0) return(NULL)
  
  # If a locus has more than one allele in the sample, one of the alleles may 
  # already be present in the mutation catalog vcf file, and still this locus 
  # will appear in the vcf file of new mutations. We do not want to add such 
  # alleles to the catalog of new mutations.
  sample_signature = get_mutation_signature(vcfinfo) 
  vcfinfo = vcfinfo[!sample_signature %in% ignore_signature, ]
  if (nrow(vcfinfo) ==0) return(NULL)
  
  newv_table <- vcatalog[0, ] # Mutations with variants not in the catalog of variants
  oldv_table <- vcatalog[0, ] # Mutations with variants already in the catalog of varaiants.
  
  ## Getting variants that are already present in the catalog but, are the result
  # of mutations that are not in the catalog yet, for example frameshifts or LoFs.
  oldv = vcfinfo$variant %in% vcatalog$variant
  if (any(oldv)) {
    ind = sapply(vcfinfo$variant[oldv], function(v)
      which(vcatalog$variant==v)[1])
    oldv_table <- vcatalog[ind,]
    oldv_table$POS = vcfinfo$POS[oldv]
    oldv_table$REF = vcfinfo$REF[oldv]
    oldv_table$ALT = vcfinfo$ALT[oldv]
  }
  
  ## New variants
  if (any(!oldv)) {
    vcfinfo = vcfinfo[!oldv,]
    newv_table =
      data.frame(variant = vcfinfo$variant, chromosome="NC_000962.3",
                 POS = vcfinfo$POS,
                 REF  = vcfinfo$REF,
                 ALT = vcfinfo$ALT,
                 # "Gene" (capitalized), not "gene": vcatalog is always run
                 # through mut_table_uniform_names() right after loading,
                 # which renames its "gene" column to "Gene" - matching that
                 # here matters because update_local_mutation_catalogs()
                 # accumulates newv_table via rbind() starting from an empty
                 # vcatalog[0, ] (which already has "Gene"). rbind() doesn't
                 # validate column names against a zero-row first argument,
                 # so a mismatched "gene" here would silently corrupt the
                 # accumulator's casing without erroring immediately - then
                 # fail later, confusingly, at `vcatalog = rbind(vcatalog,
                 # newv_table)` once vcatalog is no longer empty. Column
                 # order (not name) is what matters for the later headerless
                 # append to local_vcatalog_file, so this rename is safe.
                 Gene = gsub("_.*", "", vcfinfo$variant),
                 mutation = sapply(seq_len(nrow(vcfinfo)), function(i)
                   gsub(paste(vcfinfo$Gene_Name[i], "_", sep = ""), "", vcfinfo$variant[i])),
                 effect = vcfinfo$Annotation, 'CHANGES.vs.ver1' = NA, check.names = F)
    ## Adding resistance confidence grade to each drug for each new variant found
    drug_conf = get_drug_conf(
      mut_table = newv_table,
      res_region = res_region,
      drugs = drugs,
      LoF = LoF
    )
    newv_table = cbind(newv_table, drug_conf)
    
  }  
  return(list(oldv_table = oldv_table, newv_table = newv_table))
}
