#' Turn a sample's uncovered genomic positions into deletion "mutations"
#'
#' MTBseq's uncovered-position table records stretches of the genome with no
#' read coverage, which may represent a genomic deletion. This keeps only
#' long-enough uncovered stretches (`>= uc_length` bases, since short gaps
#' are usually just low coverage rather than true deletions) that fall in a
#' resistance-relevant region, merges adjacent uncovered positions into
#' single deletion events (see [merge_uncovered()]), and drops any deletion
#' explicitly listed in `ignore_uncovered` (known sequencing artefacts).
#'
#' The remaining deletions are matched, by resistance-region name, against
#' `vcatalog`'s explicit `<gene>_deletion` variant entries where one exists;
#' where the catalog has no explicit entry for that gene's deletion, a
#' placeholder row is synthesized with a `"3) Unfamiliar mutation"`
#' confidence grade for the relevant drug(s), since a deletion of a
#' resistance gene is not something the catalog can conclusively judge
#' without a specific entry for it.
#'
#' @param uncovered A data.frame of uncovered genomic positions for one
#'   sample (as produced by MTBseq, e.g. `*gatk_position_uncovered*`), or
#'   `NULL`/zero-row.
#' @param res_region Resistance-region coordinate table.
#' @param vcatalog The variant catalog (used to look up any explicit
#'   `<gene>_deletion` entries).
#' @param uc_length Minimum length (in bases) of an uncovered stretch to be
#'   treated as a possible deletion.
#' @param ignore_uncovered Variant names to always ignore as known artefacts
#'   (default excludes `rpoA` upstream and `rrl` deletions).
#' @return A data.frame of deletion "mutations" in the same shape as
#'   `vcatalog` rows (plus `COV`/`FREQ` set to `NA` and computed
#'   `gene_pos`/`codon_number`), or `NULL` if no qualifying deletions remain.
#' @noRd
get_feature_ablation = function(uncovered,
                                res_region,
                                vcatalog,
                                uc_length = 50,
                                ignore_uncovered = c("rpoA_upstream_deletion",
                                                     "rrl_deletion")) {
 
  if (length(uncovered)== 0 || nrow(uncovered) == 0) return(NULL)
  
  names(uncovered)[1] = "POS"
  
  if ("Allel" %in% names(uncovered))
    names(uncovered)[names(uncovered) == "Allel"] = "Allele"
  
  # take only large enough deletions
  uncovered = large_deletions(uncovered, uc_length=uc_length) # Only long enough regions are taken into account
  if (length(uncovered)== 0 || nrow(uncovered) == 0) return(NULL)
  
  # Taking only uncovered regions relevant for resistance
  x = sapply(uncovered$POS, function(p)
    sum(p>=res_region$From & p <= res_region$To) >0)
  if (sum(x) == 0) return(NULL)
  uncovered = uncovered[x,]
  
  uncovered$ResistanceRegion = sapply(uncovered$POS, function(p)
    res_region$GeneName[res_region$From<=p & res_region$To>=p][1])
  
  uncovered = merge_uncovered(uncovered) # Merging adjacent uncovered points
  variant = paste(uncovered$ResistanceRegion, "deletion", sep = "_")
  
  # Ignoring some uncovered regions that are known to be artefacts
  x = variant %in% ignore_uncovered
  if (all(x)) return(NULL)
  uncovered = uncovered[!x, ]
  variant = variant[!x]
  
  
  # Finding deletions that appear explicitly in the catalog of variants
  ind = find_id_in_table(ID = variant, 
                         df = vcatalog, 
                         id_column = "variant", 
                         mustall = FALSE, 
                         IDname = "genomic deletions")
    
  a = vcatalog[unlist(ind),]
  a$POS = uncovered$POS[sapply(ind, length)==1]
  
  # Deletions that do not appear in the catalog:
  variant = variant[!(variant %in% vcatalog$variant)]
  if (length(variant) >0) {
    b = vcatalog[seq_len(length(variant)),]
    for (i in which(sapply(vcatalog, is.character))) 
      b[[i]] = ""
    b$chromosome = "NC_000962.3"
    b$POS = uncovered$POS[sapply(ind, length)==0]
    b$variant = variant
    b$effect = "feature_ablation"
    b$effect[grep("upstream", b$variant)] = "upstream_deletion"
    b$effect[grep("downstream", b$variant)] = "downstream_deletion"
    b$Gene = variant |>
      stringr::str_replace("_(up|down)stream", "") |>
      stringr::str_replace("_deletion", "")
    for (i in seq_len(length(variant))) {
      region = variant[i] |> stringr::str_replace("_deletion", "")
      drug = res_region$Drug[res_region$GeneName==region]
      # "FQ" (fluoroquinolone) is a grouping label in res_region$Drug, not
      # a real drug code - there's no "FQ_Conf_Grade" column, only
      # "LFX_Conf_Grade"/"MXF_Conf_Grade". get_drug_conf() already expands
      # it the same way; without this, b[i, "FQ_Conf_Grade"] <- ... on a
      # data.frame silently creates a brand new column (unlike a matrix,
      # which would error) - confirmed directly: this is what broke
      # rbind(a, b) below with "numbers of columns of arguments do not
      # match" the first time a real sample had an uncovered region
      # (glpK_upstream, here) whose only associated drug is "FQ".
      if ("FQ" %in% drug)
        drug = setdiff(union(drug, c("LFX", "MXF")), "FQ")
      b[i, paste(drug, "Conf_Grade", sep = "_")] = "3) Unfamiliar mutation"
    }
    a = rbind(a,b)
  }
  n = nrow(a)
  # Adding NA's in the cover and frequency columns
  a = cbind(a, data.frame(COV = rep(NA, n), FREQ =  rep(NA, n), 
                          gene_pos =  get_uncovered_gene_pos(a, res_region), 
                          codon_number = rep(NA, n), 
                          stringsAsFactors = F))
  a$mutation[a$mutation == ""] = 
    paste("Possible deletion of bases", a$gene_pos[a$mutation == ""])
  return(a)
}
