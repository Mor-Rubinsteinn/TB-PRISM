# Getting a table of mutations annotated by SNPeff, that do not have a matching
# variant in the catalog, finding which drug they are relevant to, and giving 
# them resistance confidence grade for this drug. 
get_drug_conf = function(mut_table, 
                         res_region = empty_res_region, 
                         drugs, 
                         LoF, 
                         ignore = "downstream_gene_variant", 
                         rrdr = 761082:761162) {
  
  if (is.null(mut_table)) return(NULL)
  mut_table = mut_table_uniform_names(mut_table)
  drug_conf = matrix("", nrow = nrow(mut_table), ncol=length(drugs), 
                     dimnames = list(NULL, drugs))
  if (nrow(mut_table) > 0) {
    for (i in seq_len(nrow(mut_table))) {
      # Downstream variants do not even appear in the catalog, 
      # but since they are recorded, we just don't give them confidence grade with any drug.
      if (mut_table$effect[i] %in% ignore)
        next
      pos = mut_table$POS[i] + 
        0:(nchar(mut_table$REF[i])-1)
      # res_region_ind = which(sapply(seq_len(nrow(res_region)), function(i) 
      # sum(pos >= res_region$From[i] & pos <= res_region$To[i]) >0))
      res_region_ind = find_in_region(pos = pos, region = res_region, must = FALSE)
      if (length(res_region_ind) ==0) next
      gene = res_region$GeneName[res_region_ind][1]
      # LoF mutations leading to confidence grade 2:
      if (mut_table$effect[i] %in% LoF$effect) {
        drug = LoF$gene[[gene]]
        if (any(drug %in% drugs)) {
          drug_conf[i, drug] = "2) Assoc w R - Interim"
          next
        }
      }
      drug = res_region$Drug[res_region_ind]
      if ("FQ" %in% drug)
        drug = setdiff(union(drug, c("LFX", "MXF")), "FQ")
      # Synonymous mutations are assumed to be silent with respect to resistance
      if (mut_table$effect[i] == "synonymous_variant") {
        drug_conf[i, drug] = "4) Not assoc w R - Interim"
        next
      }
      # Non-silent variants in RRDR of rpoB
      if (any(pos %in% rrdr)) {
        drug_conf[i, "RIF_Conf_Grade"] = "2) Assoc w R - Interim"
        next
      }
      # All other new mutations get a confidence grade of 3
      drug_conf[i, drug] = "3) Uncertain significance"
    }
  }
  colnames(drug_conf) = paste(drugs, "Conf_Grade", sep = "_")
  
  return(drug_conf)
}


# MXF resitance level :
# According to the additional grading rules in table one in the WHO pdf document, 
#  • gyrA Gly88Cys, Asp94Asn, Asp94Gly, Asp94His and Asp94Tyr mutations assumed 
#   to confer high-level MXF resistance.
#  • Remaining gyrA and gyrB mutations assumed to confer low-level MXF resistance.
#  • Multiple, genetically linked low-level MXF resistance mutations have 
#  additive effects and should be considered to confer high-level MXF resistance.
add_MXF_level = function(gene, mutation, MXF_Conf_Grade) {
  ind = which(gene %in% c("gyrA", "gyrB"))
  ind = ind[grep("^(1|2)", MXF_Conf_Grade[ind])]
  # if (length(ind)==0) return(found_mutations)
  MXF_Conf_Grade[ind] = 
    gsub("Assoc w R", "Assoc w low level R", MXF_Conf_Grade[ind])
  highmut = c("Gly88Cys","Asp94Asn","Asp94Gly","Asp94His", "Asp94Tyr")
  highmutind = lapply(highmut, function(x) grep(x, mutation))
  highmutind = unlist(highmutind)
  ind = intersect(which(gene == "gyrA"), highmutind)
  if (length(ind)==0) return(MXF_Conf_Grade)
  MXF_Conf_Grade[ind] = 
    gsub("low", "high", MXF_Conf_Grade[ind])
  return(MXF_Conf_Grade)
}

# INH ressitance level:
# According to the additional grading rules in table one in the WHO pdf document, 
#  • katG mutations are assumed to confer high-level INH resistance.
#  • inhA mutations are assumed to confer low-level INH resistance.
#  • Multiple, genetically linked low-level INH resistance mutations have 
#  additive effects and should be considered to confer high-level INH resistance.
add_INH_level = function(found_mutations) {
  ind = which(found_mutations$gene == "inhA")
  ind = ind[grep("^(1|2)", found_mutations$INH_Conf_Grade[ind])]
  found_mutations$INH_Conf_Grade[ind] = 
    gsub("Assoc w R", "Assoc w low level R", found_mutations$INH_Conf_Grade[ind])
  ind = which(found_mutations$gene == "katG")
  ind = ind[grep("^(1|2)", found_mutations$INH_Conf_Grade[ind])]
  found_mutations$INH_Conf_Grade[ind] = 
    gsub("Assoc w R", "Assoc w high level R", found_mutations$INH_Conf_Grade[ind])
  return(found_mutations)
}

add_mutation_res_level = function(found_mutations, drug, highlevel) {
  confname = paste0(drug, "_Conf_Grade")
  Conf_Grade = found_mutations[[confname]]
  ind = grep("^(1|2)", Conf_Grade)
  Conf_Grade[ind] = 
    gsub("Assoc w R", "Assoc w low level R", Conf_Grade[ind])
  
  ind = ind[found_mutations$gene[ind] %in% highlevel$gene]
  if (length(ind) >0 & "mutations" %in% names(highlevel))
    ind= ind[found_mutations$mutation[ind] %in% highlevel$mutations]
  Conf_Grade[ind] = gsub("low", "high", Conf_Grade[ind])
  found_mutations[[confname]] = Conf_Grade 
  return(found_mutations)
}

get_drug_mutations_table = function(found_mutations, 
                                    drug, 
                                    res_region) {
  confname = paste0(drug, "_Conf_Grade")
  conf = found_mutations[[confname]]
  if (all(conf == "")) return(NULL)
  drugmut = found_mutations[grep("^[0-9]", conf), ]
  drugmut = mut_table_uniform_names(drugmut)
  drugmut$Product = sapply(drugmut$gene, function(gene)
    res_region$Product[res_region$GeneName==gene][1])
  drugmut$Subst = gsub("^(c|p|n)\\.", "", drugmut$mutation)
  drugmut$Subst = gsub("&(c|p|n)\\.", "&", drugmut$Subst)
  
  mut = drugmut[c("POS", "REF", "ALT", "gene", "Subst", "effect", "FREQ", "COV",
                  confname, "gene_pos", "codon_number", "Product")]
  names(mut) = c("Genomic Position", "Ref", "Alterenative allele", "Gene", 
                 "Subst", "Effect", "Freq", "Cov", "Resistance confidence",
                 "Gene position", "Codon number", "Product")
  mut = mut[order(mut$`Resistance confidence`), ]
  x = which(nchar(mut[["Codon number"]]) == 0)
  mut[x, length(mut)] = "NA"
  return(mut)
}

# Resistance mutations in katG induce high level isoniazid resistance.
# Resistance mutations in inhA induce low level isoniazid resistance.
# Multiple resistance mutations in inhA induce high level isoniazid resistance. 
additional_rule_INH = function(drugsummary, drugmut, drug) {
  if (drugsummary %in% c("Mutation conferring high level resistance", 
                        "Mutation with high probability for high level resistance"))
    return(drugsummary)
  
  if (length(grep("^(1|2))", drugmut$`Resistance confidence`)) > 1)
     return(paste("Mutations with high probability for high level resistance", 
                "; comment: Multiple, genetically linked low-level resistance mutations have", 
                " additive effects and should be considered to confer high-level INH resistance.", sep = ""))
  return(drugsummary)
}

# Some resistance mutations in gyrA induce high level moxifloxacin resistance.
# Resistance mutations in inhA induce low level resistance.
# Multiple resistance mutations in inhA induce high level resistance. 
additional_rule_MFX = function(drugsummary, drugmut, drug) {
  if (drugsummary == "Mutation conferring high level resistance")
    return(drugsummary)
  x = character()
  if (length(grep("^(1|2))", drugmut$`Resistance confidence`)) > 1)
    x = c(x, paste("Mutations with high probability for high level resistance", 
                   "; comment: Multiple, genetically linked low-level resistance mutations have", 
                   " additive effects and should be considered to confer high-level MFX resistance.", sep = ""))
  if (length(grep("^1)", drugmut$`Resistance confidence`)) == 1)
    x = c(x, "Mutation conferring low level resistance")
  if (length(x) == 0 & length(grep("^2)", drugmut$`Resistance confidence`)) == 1)
    x = "Mutation with high probability for low level resistance"
  x = unique(x)
  if (length(x) >1) {
    x[-1] = gsub("Mutation ", "mutation", x[-1])
  }
  return(paste(x, collapse = " and "))
}

# Rv0678 mutations cannot confer resistance if genetically linked with LoF
# variants in mmpL5 (epistasis).
additional_rule_BDQ_CFZ = function(drugsummary, drugmut, drug, LoF_grade2) {
  LoF_effect = LoF_grade2$effect
  
  if (sum(drugmut$GeneName ==  "Rv0678" & drugmut$`Resistance confidence` %in%
          c("1) Assoc w R", "2) Assoc w R - Interim")) > 0) {
    if (sum(drugmut$GeneName == "mmpL5" & drugmut$effect %in% LoF_effect) >0) {
      shortmut = drugmut[drugmut$GeneName !=  "Rv0678", ]
      if (nrow(shortmut)==0) 
        drugsummary = "No resistance associated mutation was found" else {
          conf = sort(shortmut$`Resistance confidence`)
          drugsummary = top_mutation_conf(conf)
        }
      drugsummary = paste(drugsummary, ", comment: Rv0678 mutations cannot confer resistance if genetically linked with LoF
variants in mmpL5 (epistasis).") 
    } else return(drugsummary)
  } else return(drugsummary)
}

# eis promoter mutations cannot confer resistance if genetically linked with
# LoF variants in eis coding region (epistasis).
additional_rule_AMK_KAN = function(drugsummary, drugmut, drug, LoF_grade2) {
  LoF_effect = LoF_grade2$effect
  if (sum(drugmut$GeneName == "eis" & drugmut$effect %in% LoF_effect) ==0)
    return(drugsummary)
  if (sum(drugmut$GeneName == "eis" & 
          drugmut$`Resistance confidence` %in% c("1) Assoc w R", "2) Assoc w R - Interim") &
          drugmut$effect == "upstream_gene_variant")>0) {
    shortmut = drugmut[drugmut$GeneName != "eis", ]
    if (nrow(shortmut)==0) 
      drugsummary = "No resistance associated mutation was found" else {
        conf = sort(shortmut$`Resistance confidence`)
        drugsummary = top_mutation_conf(conf)
    }
    drugsummary = paste(drugsummary, "; comment: eis promoter mutations cannot",
                        " confer resistance if genetically linked with LoF variants in eis coding", 
                        " region (epistasis).", sep="") 
  }
  return(drugsummary)
}

canetti_PZA_rule = function(lineage, drugsummary) {
  i = grep("canet+i+", lineage$`Homolka species`)
  if (length(i) > 0 && lineage$SampleID[i] == samplename)
    drugsummary[["PZA"]] = "intrinsically resistant (M. canettii)"
  return(drugsummary)
}

additional_rule = function(drugsummary, drugmut, drug, LoF_grade2) {
  # if (drug == "DLM") 
    # return(additional_rule_DLM(drugsummary, drugmut, drug))
  x = grep("(conferring|high probability)", drugsummary, ignore.case = T)
  if (length(x) == 0) return(drugsummary)
  if (drug == "INH") return(additional_rule_INH(drugsummary, drugmut, drug))
  if (drug == "MFX") return(additional_rule_MFX(drugsummary, drugmut, drug))
  if (drug %in% c("BDQ", "CFZ")) return(additional_rule_BDQ_CFZ(drugsummary, drugmut, drug, LoF_grade2))
  if (drug %in% c("AMK", "KAN")) return(additional_rule_AMK_KAN(drugsummary, drugmut, drug, LoF_grade2))
  return(drugsummary)
}

top_mutation_conf = function(mutation_conf) {
  mutation_conf = sort(mutation_conf)
  drugsummary = switch(mutation_conf[1], 
                       "5) Not assoc w R" = "No resistance associated mutation was found",
                       "4) Not assoc w R - Interim" = "No resistance associated mutation was found",
                       "3) Uncertain significance" = "Mutation with unknown association with resistance",
                       "3) Unfamiliar mutation" = "Mutation with unknown association with resistance",
                       "2) Assoc w R - Interim" = "Mutation with high probability for resistance",
                       "2) Assoc w high level R - Interim" = 
                         "Mutation with high probability for high level resistance",
                       "2) Assoc w low level R - Interim" = 
                         "Mutation with high probability for low level resistance",
                       "1) Assoc w R" = "Mutation conferring resistance", 
                       "1) Assoc w high level R" =  "Mutation conferring high level resistance",
                       "1) Assoc w low level R" =  "Mutation conferring low level resistance")
  return(drugsummary)
}

get_drug_summary = function(drugmut, drug) {
  if (is.null(drugmut)) return("No Mutation was found")
  drugsummary = top_mutation_conf(drugmut$`Resistance confidence`)
  drugsummary = additional_rule(drugsummary, drugmut, drug, LoF_grade2)
  return(drugsummary)
}

