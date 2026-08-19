
# In the previous step, the pipeline took the realigned GATK bam file crated by MTBseq,
# compared it to the reference genome in resistance relevant genomic regions only,
# and identified mutations in resistance relevant genomic regions.
# The output of that step was an annotated vcf files.

# This function gets a table of mutations found in a sample, and the catalog of
# resistance variants, and create a resistance report
# For each drug, the report includes all mutations in the region associated with
# resistance to this drug, and a prediction for the susceptibility to this drug.

get_resistance = function(mutations,
                            deletions,
                            drugnames,
                            highlevel_res,
                            LoF_grade2,
                            res_region,
                            lineage) {
  if (!is.null(deletions) & !is.null(mutations)) {
    mutations = mutations[names(mutations) %in% names(deletions)]
    deletions = deletions[names(mutations)]
  }
  res_variants = rbind(mutations, deletions)

  missing_gene = grep("[A-Za-z]", res_variants$Gene, invert = T)
  res_variants$Gene[missing_gene] =
    gsub("_.*", "", res_variants$variant[missing_gene])

  # Resistance mutations for isoniazid or moxifloxacin confer either high level
  # resistance (resistance to high concentration of the drug) or low level resistance.
  for (drug in names(highlevel_res))
    res_variants = add_mutation_res_level(res_variants, drug, highlevel_res[[drug]])

  drugmut = lapply(drugnames, function(drug)
    get_drug_mutations_table(found_mutations = res_variants,
                             drug = drug,
                             res_region = res_region))
  names(drugmut) = drugnames

  # Summarizing tne resistance to each drug from mutations
  drugsummary = lapply(drugnames, function(drug)
    get_drug_summary(drugmut[[drug]], drug, LoF_grade2))
  names(drugsummary) = drugnames

  drugsummary = canetti_PZA_rule(drugsummary = drugsummary, lineage = lineage)


  resistance = lapply(drugnames, function(drug) list(mutations = drugmut[[drug]],
                                                    summary = drugsummary[[drug]]))
  names(resistance) = drugnames
  return(resistance)
}
