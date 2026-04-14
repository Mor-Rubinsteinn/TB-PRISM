
empty_res_region = data.frame(GeneID = character(), 
                              GeneName = character(),
                              From = numeric(),
                              To = numeric(), 
                              Drug = character())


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
  # if ("MXF" %in% names(drug_conf))
  #   drug_conf[, "MXF"] = add_MXF_level(mut_table$gene, mut_table$mutation, 
  #                                      drug_conf[, "MXF"])
  # if ("INH" %in% names(drug_conf))
  #   drug_conf[, "INH"] = add_INH_level(mut_table$gene, mut_table$mutation, 
  #                                      drug_conf[, "INH"])
  colnames(drug_conf) = paste(drugs, "Conf_Grade", sep = "_")
  
  return(drug_conf)
}

mutations_id_variant = function(catalog_m) {
  catalog_m$ID = gsub(".*;ID=", "", catalog_m$INFO)
  catalog_m$variant = gsub("^graded_variant=", "", 
                           gsub(";ID=.*", "", catalog_m$INFO))
  catalog_m = catalog_m[names(catalog_m) != "INFO"]
  return(catalog_m)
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

get_drug_mutations = function(found_mutations, drug) {
  conf = found_mutations[[paste(drug, "_Conf_Grade", sep = "")]]
  if (all(conf == "")) return(NULL)
  drugmut = found_mutations[grep("^[0-9]", conf), ]
  mut = drugmut[c("position", "effect", "reference_nucleotide", 
                  "alternative_nucleotide", "frequency", "cover", "gene")]
  mut$Product = sapply(mut$gene, function(gene)
    res_region$Product[res_region$GeneName==gene][1])
  mut$Subst = gsub("^(c|p|n)\\.", "", drugmut$mutation)
  mut$Subst = gsub("&(c|p|n)\\.", "&", mut$Subst)
  mut = cbind(mut, drugmut[c("gene_pos", "codon_number", 
                             paste(drug, "_Conf_Grade", sep = ""), "CHANGES vs ver1")])
  names(mut) = c("Genomic Position", "effect", "Ref", "Allele", "Freq", "Cov", 
                 "GeneName", "Product", "Subst", "gene_pos", "codon_number", 
                 "Mutation Confidence", "CHANGES vs ver1")
  mut = mut[order(mut$`Mutation Confidence`), ]
  x = which(nchar(mut[[length(mut)]]) == 0)
  mut[x, length(mut)] = "NA"
  return(mut)
}



# Resistance mutations in katG induce high level isoniazid resistance.
# Resistance mutations in inhA induce low level isoniazid resistance.
# Multiple resistance mutations in inhA induce high level isoniazid resistance. 
additional_rule_INH = function(drugsummary, drugmut, drug) {
  x = character()
  if (sum(drugmut$GeneName[grep("^1)", drugmut$`Mutation Confidence`)] == "katG") > 0)
    return("Mutation conferring high level resistance")
  if (sum(drugmut$GeneName[grep("^2)", drugmut$`Mutation Confidence`)] == "katG") > 0)
    x = c(x, "Mutation with high probability for high level resistance")
  if (sum(drugmut$GeneName[grep("^(1|2))", drugmut$`Mutation Confidence`)] == "inhA") > 1)
    x = c(x, paste("Mutations with high probability for high level resistance", 
                   "; comment: Multiple, genetically linked low-level resistance mutations have", 
                   " additive effects and should be considered to confer high-level INH resistance.", sep = ""))
  if (sum(drugmut$GeneName[grep("^1)", drugmut$`Mutation Confidence`)] == "inhA") == 1)
    x = c(x, "Mutation conferring low level resistance")
  if (length(x) == 0 & sum(drugmut$GeneName[grep("^2)", drugmut$`Mutation Confidence`)] == "inhA") == 1)
    x = "Mutation with high probability for low level resistance"
  x = unique(x)
  if (length(x) >1) {
    x[-1] = gsub("Mutation ", "mutation", x[-1])
  }
  return(paste(x, collapse = "; and "))
}

# Some resistance mutations in gyrA induce high level moxifloxacin resistance.
# Resistance mutations in inhA induce low level resistance.
# Multiple resistance mutations in inhA induce high level resistance. 
additional_rule_MFX = function(drugsummary, drugmut, drug) {
  x = character()
  highmut = c("Gly88Cys","Asp94Asn","Asp94Gly","Asp94His", "Asp94Tyr")
  if (sum(drugmut$GeneName == "gyrA" & drugmut$Subst %in% highmut) > 0)
    return("Mutation conferring high level resistance")
  if (length(grep("^(1|2))", drugmut$`Mutation Confidence`)) > 1)
    x = c(x, paste("Mutations with high probability for high level resistance", 
                   "; comment: Multiple, genetically linked low-level resistance mutations have", 
                   " additive effects and should be considered to confer high-level MFX resistance.", sep = ""))
  if (length(grep("^1)", drugmut$`Mutation Confidence`)) == 1)
    x = c(x, "Mutation conferring low level resistance")
  if (length(x) == 0 & length(grep("^2)", drugmut$`Mutation Confidence`)) == 1)
    x = "Mutation with high probability for low level resistance"
  x = unique(x)
  if (length(x) >1) {
    x[-1] = gsub("Mutation ", "mutation", x[-1])
  }
  return(paste(x, collapse = " and "))
}

additional_rule_BDQ_CFZ = function(drugsummary, drugmut, drug) {
  LoF_effect = c("feature_ablation", "start_lost", "stop_gained", "LoF")
  if (sum(drugmut$GeneName == "Rv0678" & drugmut$`Mutation Confidence` %in%
          c("1) Assoc w R", "2) Assoc w R - Interim")) > 0) {
    if (sum(drugmut$GeneName == "mmpL5" & drugmut$effect %in% LoF_effect) >0) {
      shortmut = drugmut[drugmut$GeneName != "Rv0678", ]
      if (nrow(shortmut)==0) 
        drugsummary = "No resistance associated mutation was found" else {
          conf = sort(shortmut$`Mutation Confidence`)
          drugsummary = switch(conf[1], 
                               "5) Not assoc w R" = "No resistance associated mutation was found",
                               "4) Not assoc w R - Interim" = "No resistance associated mutation was found",
                               "3) Uncertain significance" = "Mutation with unknown association with resistance",
                               "2) Assoc w R - Interim" = "Mutation with high probability for resistance",
                               "1) Assoc w R" = "Mutation conferring resistance")
        }
      drugsummary = paste(drugsummary, ", comment: Rv0678 mutations cannot confer resistance if genetically linked with LoF
variants in mmpL5 (epistasis).") 
    } else return(drugsummary)
  } else return(drugsummary)
}

additional_rule_AMK_KAN = function(drugsummary, drugmut, drug) {
  LoF_effect = c("feature_ablation", "start_lost", "stop_gained", "LoF")
  if (sum(drugmut$GeneName == "eis" & drugmut$effect %in% LoF_effect) >0) {
    if (sum(drugmut$GeneName == "eis" & drugmut$`Mutation Confidence` %in%
            c("1) Assoc w R", "2) Assoc w R - Interim") &
            drugmut$effect == "upstream_gene_variant")>0) {
      shortmut = drugmut[drugmut$GeneName != "eis", ]
      if (nrow(shortmut)==0) 
        drugsummary = "No resistance associated mutation was found" else {
          conf = sort(shortmut$`Mutation Confidence`)
          drugsummary = switch(conf[1], 
                               "5) Not assoc w R" = "No resistance associated mutation was found",
                               "4) Not assoc w R - Interim" = "No resistance associated mutation was found",
                               "3) Uncertain significance" = "Mutation with unknown association with resistance",
                               "2) Assoc w R - Interim" = "Mutation with high probability for resistance",
                               "1) Assoc w R" = "Mutation conferring resistance")
        }
      drugsummary = paste(drugsummary, "; comment: eis promoter mutations cannot",
                          " confer resistance if genetically linked with LoF variants in eis coding", 
                          " region (epistasis).", sep="") 
    } else return(drugsummary)
  }  else return(drugsummary)
}

canetti_PZA_rule = function(samplename, MTBseqdir, drugsummary) {
  f  = paste(MTBseqdir, "/Classification/Strain_Classification.tab", sep = "")
  if (!file.exists(f)) return(drugsummary)
  lineage = read.delim(f, stringsAsFactors = F, check.names = F)
  for (i in which(sapply(lineage, class) == "character"))
    lineage[[i]] = gsub("^'", "", lineage[[i]])
  i = grep("canetti", lineage$`Homolka species`)
  if (length(i) > 0 && lineage$SampleID[i] == samplename)
    drugsummary[["PZA"]] = "intrinsically resistant (M. canetii)"
  return(drugsummary)
}

additional_rule_DLM = function(drugsummary, drugmut, drug) {
  if (length(grep("^(1|2)", drugmut$`Mutation Confidence`)) >0) return(drugsummary)
  if (sum(drugmut$GeneName == "fbiC" & drugmut$Subst == "Ala855fs") >0) {
    comment = paste("fbiC_Ala855fs originally counted as 'associated with resistance-interim',",
                    "but this frameshift mutation is at the very end of the gene. In addition,", 
                    "among the few isolates that have the mutaion and were tested for DLM, none", 
                    "was resistant. Following an e-mail discussion with Claudio U. Köser and Sacha", 
                    "Laurent we decided to grade this mutation 'Not associated with resistance-interim'.")
    drugsummary = paste(drugsummary, "; comment: ", comment, sep="") 
  } 
  return(drugsummary)
}

additional_rule = function(drugsummary, drugmut, drug) {
  if (drug == "DLM") 
    return(additional_rule_DLM(drugsummary, drugmut, drug))
  if (!drugsummary %in% c("_Mutation with high probability for resistance", "Mutation conferring resistance"))
    return(drugsummary)
  if (drug == "INH") return(additional_rule_INH(drugsummary, drugmut, drug))
  if (drug == "MFX") return(additional_rule_MFX(drugsummary, drugmut, drug))
  if (drug %in% c("BDQ", "CFZ")) return(additional_rule_BDQ_CFZ(drugsummary, drugmut, drug))
  if (drug %in% c("AMK", "KAN")) return(additional_rule_AMK_KAN(drugsummary, drugmut, drug))
  return(drugsummary)
}

get_drug_summary = function(drugmut, drug) {
  if (is.null(drugmut)) return("No Mutation was found")
  conf = sort(drugmut$`Mutation Confidence`)
  drugsummary = switch(conf[1], 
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
  drugsummary = additional_rule(drugsummary, drugmut, drug)
  return(drugsummary)
}

get_resistance = function(samplename, vcffile, MTBseqdir) {
  found_mutations = vcf2catalog(vcffile, samplename)
  # Adding feature ablations, identified by MTBseq
  log_info("Adding feature ablations, identified by MTBseq")
  found_mutations = rbind(found_mutations, 
                          get_feature_ablation(samplename, MTBseqdir, res_region, catalog))
  missing_gene = grep("[A-Za-z]", found_mutations$gene, invert = T)
  found_mutations$gene[missing_gene] = 
    gsub("_.*", "", found_mutations$variant[missing_gene])
  found_mutations = add_INH_level(found_mutations)
  found_mutations = add_MXF_level(found_mutations)
  drugmut = lapply(druglist, function(drug)
    get_drug_mutations(found_mutations, drug))
  names(drugmut) = druglist
  # Summarizing tne resistance to each drug from mutations
  log_info("Summarizing tne resistance to each drug from mutations")
  drugsummary = lapply(druglist, function(drug)
    get_drug_summary(drugmut[[drug]], drug))
  names(drugsummary) = druglist
  drugsummary = canetti_PZA_rule(samplename, MTBseqdir, drugsummary)
  resistance = lapply(druglist, function(drug) list(mutations = drugmut[[drug]], 
                                                    summary = drugsummary[[drug]]))
  names(resistance) = druglist
  return(resistance)
}
