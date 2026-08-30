
# In the previous step, the pipeline took the realigned GATK bam file crated by MTBseq,
# compared it to the reference genome in resistance relevant genomic regions only,
# and identified mutations in resistance relevant genomic regions.
# The output of that step was an annotated vcf files.

# This function gets a table of mutations found in a sample, and the catalog of
# resistance variants, and create a resistance report
# For each drug, the report includes all mutations in the region associated with
# resistance to this drug, and a prediction for the susceptibility to this drug.

#' Build the complete per-drug resistance report for one sample
#'
#' Combines a sample's point mutations (already graded against the catalog,
#' see [mutations_2_catalog()]) with its deletion "mutations" (see
#' [get_feature_ablation()]) into one table, fills in any missing gene names,
#' applies high/low resistance-level splitting for drugs with two-tier
#' grading (e.g. isoniazid, moxifloxacin - see [add_mutation_res_level()]),
#' then for each drug builds its mutation subset ([get_drug_mutations_table()])
#' and a plain-text susceptibility summary ([get_drug_summary()]). Finally
#' applies the *M. canettii*-specific PZA intrinsic-resistance override (see
#' [canetti_PZA_rule()]).
#'
#' @param mutations This sample's point mutations, graded against the
#'   catalog (columns include `Gene`, `variant`, and `<drug>_Conf_Grade` for
#'   each drug).
#' @param deletions This sample's deletion "mutations", in the same shape
#'   (may be `NULL`).
#' @param drugnames Character vector of drug codes to report on.
#' @param highlevel_res Named list (by drug) of high/low resistance-level
#'   rules, each with `gene` (and optionally `mutations`) identifying which
#'   mutations count as high-level.
#' @param LoF_grade2 Loss-of-function config (effect terms / gene-drug map)
#'   used by the epistasis rules inside [get_drug_summary()].
#' @param res_region Resistance-region coordinate table.
#' @param lineage This sample's row(s) of lineage-classification results,
#'   used to detect *M. canettii* isolates for the PZA rule.
#' @return A named list (by drug) of `list(mutations = <table>, summary =
#'   <text>)`.
#' @noRd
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
