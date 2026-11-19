#' Give catalogued loss-of-function variants the LoF grade for drugs the catalog left ungraded
#'
#' The loss-of-function rule (`LoF$effect` variants in a `LoF$gene` gene are
#' grade `"2) Assoc w R - Interim"` for that gene's drug(s)) is applied by
#' [get_drug_conf()] only to variants that are *new* to the catalog. A variant
#' that is already in the WHO catalog uses the catalog's own grades, and the
#' catalog leaves some drug columns blank for such variants - e.g.
#' `Rv0678_p.Tyr92*` has BDQ = grade 2 but a blank CFZ, although the rule
#' covers both drugs, so the stop codon never showed up under Clofazimine.
#' This fills exactly those blanks (a missing or `""` grade) with the rule's
#' grade, for every gene-drug pair in `LoF$gene`. A grade the catalog did
#' give - including a deliberate "not associated" one - is never changed.
#'
#' `LoF$effect` lists both `"frameshift_variant"` (SnpEff's term) and
#' `"frameshift"` (what the catalog itself calls them).
#'
#' @param vcatalog Variant catalog, after [mut_table_uniform_names()] (needs
#'   `Gene` and `effect` columns, plus `<drug>_Conf_Grade` columns).
#' @param LoF Loss-of-function config: a list with `$effect` and `$gene`
#'   (gene name -> drug code(s)).
#' @return `vcatalog` with the blank LoF grades filled in.
#' @noRd
fill_LoF_grades = function(vcatalog, LoF) {
  is_lof = vcatalog$effect %in% LoF$effect
  for (gene in names(LoF$gene)) {
    rows = which(is_lof & vcatalog$Gene == gene)
    for (drug in unlist(LoF$gene[[gene]])) {
      col = paste0(drug, "_Conf_Grade")
      if (length(rows) == 0 || !col %in% names(vcatalog)) next
      grade = vcatalog[[col]][rows]
      blank = rows[is.na(grade) | grade == ""]
      vcatalog[[col]][blank] = "2) Assoc w R - Interim"
    }
  }
  vcatalog
}

#' Assign a resistance confidence grade to newly-found (uncatalogued) mutations
#'
#' Given mutations annotated by SnpEff that have no matching variant in the
#' catalog yet, determines which resistance region (and hence which drug(s))
#' each falls in, and assigns a confidence grade per the following rules,
#' checked in order: mutations in `ignore` effect categories (default
#' `downstream_gene_variant`) get no grade at all, since they don't even
#' belong in the catalog; loss-of-function effects (`LoF$effect`) in a gene
#' listed in `LoF$gene` get grade `"2) Assoc w R - Interim"` for that gene's
#' associated drug(s); synonymous mutations get `"4) Not assoc w R -
#' Interim"` (assumed silent with respect to resistance); non-synonymous
#' mutations that fall in rpoB's Rifampicin Resistance Determining Region
#' (`rrdr`) get `"2) Assoc w R - Interim"` for RIF specifically; everything
#' else gets the default `"3) Uncertain significance"`. Fluoroquinolone
#' (`"FQ"`) region hits are expanded to both `LFX` and `MXF`, since the
#' catalog doesn't distinguish which fluoroquinolone a region applies to.
#'
#' @param mut_table Mutations to grade, with SnpEff `effect`/`POS`/`REF`
#'   columns (run through [mut_table_uniform_names()] internally).
#' @param res_region Resistance-region coordinate table.
#' @param drugs Character vector of drug codes to produce grade columns for.
#' @param LoF Loss-of-function config: a list with `$effect` (SnpEff
#'   annotation terms treated as LoF) and `$gene` (gene name -> drug(s)
#'   mapping).
#' @param ignore SnpEff effect terms to skip grading entirely (default
#'   `"downstream_gene_variant"`).
#' @param rrdr Genomic positions making up rpoB's Rifampicin Resistance
#'   Determining Region (default `761082:761162`).
#' @return A character matrix, one row per `mut_table` row and one column
#'   per drug (named `"<drug>_Conf_Grade"`), holding each mutation's
#'   confidence grade for that drug (`""` where not applicable), or `NULL`
#'   if `mut_table` is `NULL`.
#' @noRd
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
        # "RIF", not "RIF_Conf_Grade": drug_conf's columns are still the
        # bare drug codes at this point in the loop (see dimnames above) -
        # the "_Conf_Grade" suffix is only added afterwards, once, via
        # colnames(drug_conf) below. Confirmed directly: indexing by the
        # suffixed name here throws "subscript out of bounds" the moment a
        # mutation actually falls in the RRDR.
        drug_conf[i, "RIF"] = "2) Assoc w R - Interim"
        next
      }
      # All other new mutations get a confidence grade of 3
      drug_conf[i, drug] = "3) Uncertain significance"
    }
  }
  colnames(drug_conf) = paste(drugs, "Conf_Grade", sep = "_")

  return(drug_conf)
}


#' Generalized high/low resistance-level split for a drug's mutations
#'
#' Driven by config rather than hard-coded per drug: grade-1/2 mutations for `drug` are
#' downgraded to `"Assoc w low level R"` by default, then upgraded back to
#' `"Assoc w high level R"` for mutations matching `highlevel` (a gene list,
#' optionally further restricted to specific `mutations`). This is the
#' version actually used by [get_resistance()] for every drug listed in
#' `config$resistance$highlevel_res`.
#'
#' @param found_mutations A mutation table with `Gene`, `mutation`, and
#'   `"<drug>_Conf_Grade"` columns.
#' @param drug Drug code (used to build the `"<drug>_Conf_Grade"` column
#'   name).
#' @param highlevel A list with `gene` (genes whose mutations count as
#'   high-level) and optionally `mutations` (further restricting to
#'   specific mutation strings within those genes).
#' @return `found_mutations` with the drug's confidence-grade column
#'   updated to reflect high/low resistance level.
#' @noRd
add_mutation_res_level = function(found_mutations, drug, highlevel) {
  confname = paste0(drug, "_Conf_Grade")
  Conf_Grade = found_mutations[[confname]]
  ind = grep("^(1|2)", Conf_Grade)
  Conf_Grade[ind] =
    gsub("Assoc w R", "Assoc w low level R", Conf_Grade[ind])

  ind = ind[found_mutations$Gene[ind] %in% highlevel$gene]
  if (length(ind) >0 & "mutations" %in% names(highlevel))
    ind= ind[found_mutations$mutation[ind] %in% highlevel$mutations]
  Conf_Grade[ind] = gsub("low", "high", Conf_Grade[ind])
  found_mutations[[confname]] = Conf_Grade
  return(found_mutations)
}

#' Build a drug's report-ready mutation table from all graded mutations
#'
#' Selects only rows where `found_mutations`'s `"<drug>_Conf_Grade"` column
#' is set to a graded value (starting with a digit); returns `NULL` if the
#' drug has no graded mutations at all. Renames/reorders the selected
#' columns into the human-readable report format, sorts by confidence grade
#' (best/most-confident first), and fills blank codon numbers with `"NA"`.
#'
#' @param found_mutations The sample's combined (point + deletion) mutation
#'   table, with a `"<drug>_Conf_Grade"` column already present.
#' @param drug Drug code (used to build the `"<drug>_Conf_Grade"` column
#'   name).
#' @param res_region Resistance-region coordinate table, used to look up
#'   each gene's `Product` description.
#' @return A data.frame with columns `Genomic Position`, `Ref`, `Alternative
#'   allele`, `Gene`, `Subst`, `Effect`, `Freq`, `Cov`, `Resistance
#'   confidence`, `Gene position`, `Codon number`, `Product`, sorted by
#'   resistance confidence; `NULL` if `drug` has no graded mutations.
#' @noRd
get_drug_mutations_table = function(found_mutations,
                                    drug,
                                    res_region) {
  confname = paste0(drug, "_Conf_Grade")
  conf = found_mutations[[confname]]
  if (all(conf == "")) return(NULL)
  drugmut = found_mutations[grep("^[0-9]", conf), ]
  drugmut = mut_table_uniform_names(drugmut)
  drugmut$Product = sapply(drugmut$Gene, function(gene)
    res_region$Product[res_region$GeneName==gene][1])
  drugmut$Subst = gsub("^(c|p|n)\\.", "", drugmut$mutation)
  drugmut$Subst = gsub("&(c|p|n)\\.", "&", drugmut$Subst)

  mut = drugmut[c("POS", "REF", "ALT", "Gene", "Subst", "effect", "FREQ", "COV",
                  confname, "gene_pos", "codon_number", "Product")]
  names(mut) = c("Genomic Position", "Ref", "Alternative allele", "Gene",
                 "Subst", "Effect", "Freq", "Cov", "Resistance confidence",
                 "Gene position", "Codon number", "Product")
  mut = mut[order(mut$`Resistance confidence`), ]
  x = which(nchar(mut[["Codon number"]]) == 0)
  mut[x, length(mut)] = "NA"
  return(mut)
}

#' Additive-effect override: multiple low-level inhA mutations imply high-level INH resistance
#'
#' Resistance mutations in katG induce high-level isoniazid resistance,
#' while resistance mutations in inhA induce only low-level resistance -
#' *unless* more than one grade-1/2 mutation is present, in which case their
#' genetically-linked additive effect is assumed to raise it to high-level.
#' If `drugsummary` already indicates high-level resistance, it's returned
#' unchanged.
#'
#' @param drugsummary The drug's current summary text (from
#'   [top_mutation_conf()]).
#' @param drugmut The drug's mutation table (with `Resistance confidence`).
#' @param drug Drug code (unused here beyond call-site symmetry with the
#'   other `additional_rule_*` functions).
#' @return The (possibly upgraded) summary text.
#' @noRd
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

#' Additive-effect and single-mutation overrides for the moxifloxacin summary
#'
#' If `drugsummary` already indicates high-level resistance, returned
#' unchanged. Otherwise, in order, the first of these that applies wins:
#' more than one grade-1/2 mutation is treated as having an additive effect
#' implying high-level resistance (genetically linked low-level mutations);
#' failing that, exactly one grade-1 mutation gives a low-level-resistance
#' summary; failing that, exactly one grade-2 mutation (with no grade-1
#' present) gives a "high probability for low level resistance" summary.
#' These are mutually exclusive resistance-level calls for the same drug,
#' not phrases to combine - e.g. one grade-1 plus one grade-2 mutation
#' (2 total) must resolve to the additive-effect high-level call only, not
#' also the single-grade-1 low-level call.
#'
#' @param drugsummary The drug's current summary text (from
#'   [top_mutation_conf()]).
#' @param drugmut The drug's mutation table (with `Resistance confidence`).
#' @param drug Drug code (unused here beyond call-site symmetry with the
#'   other `additional_rule_*` functions).
#' @return The (possibly rewritten) summary text.
#' @noRd
additional_rule_MXF = function(drugsummary, drugmut, drug) {
  if (drugsummary == "Mutation conferring high level resistance")
    return(drugsummary)
  if (length(grep("^(1|2))", drugmut$`Resistance confidence`)) > 1)
    return(paste("Mutations with high probability for high level resistance",
                 "; comment: Multiple, genetically linked low-level resistance mutations have",
                 " additive effects and should be considered to confer high-level MXF resistance.", sep = ""))
  if (length(grep("^1)", drugmut$`Resistance confidence`)) == 1)
    return("Mutation conferring low level resistance")
  if (length(grep("^2)", drugmut$`Resistance confidence`)) == 1)
    return("Mutation with high probability for low level resistance")
  return(drugsummary)
}

#' Epistasis override: Rv0678 resistance mutations silenced by mmpL5 LoF
#'
#' Rv0678 mutations cannot confer bedaquiline/clofazimine resistance if
#' genetically linked with a loss-of-function variant in mmpL5. When both
#' are present in the sample, this drops the Rv0678 mutations from
#' consideration and recomputes the summary from the sample's remaining
#' mutations for this drug (or reports no resistance-associated mutation if
#' none remain), appending an explanatory comment either way. Returns
#' `drugsummary` unchanged if the epistasis condition isn't met.
#'
#' @param drugsummary The drug's current summary text (from
#'   [top_mutation_conf()]).
#' @param drugmut The drug's mutation table (with `Gene`, `Effect`,
#'   `Resistance confidence`).
#' @param drug Drug code (unused here beyond call-site symmetry with the
#'   other `additional_rule_*` functions).
#' @param LoF_grade2 Loss-of-function config; `$effect` gives the SnpEff
#'   annotation terms treated as LoF.
#' @return The (possibly rewritten) summary text, with an epistasis comment
#'   appended when the override applies.
#' @noRd
additional_rule_BDQ_CFZ = function(drugsummary, drugmut, drug, LoF_grade2) {
  LoF_effect = LoF_grade2$effect

  if (sum(drugmut$Gene ==  "Rv0678" & drugmut$`Resistance confidence` %in%
          c("1) Assoc w R", "2) Assoc w R - Interim")) > 0) {
    if (sum(drugmut$Gene == "mmpL5" & drugmut$Effect %in% LoF_effect) >0) {
      shortmut = drugmut[drugmut$Gene !=  "Rv0678", ]
      if (nrow(shortmut)==0)
        drugsummary = "No resistance associated mutation was found" else {
          conf = sort(shortmut$`Resistance confidence`)
          drugsummary = top_mutation_conf(conf)
        }
      # One line, and "; comment:" like the other rules: the report reader
      # (io_read_resistance()) expects a drug's summary on a single line, and
      # the analyses cut it at the ";" to get the plain summary. The text used
      # to contain a line break, which made reports with this comment unreadable.
      drugsummary = paste0(drugsummary, "; comment: Rv0678 mutations cannot confer resistance",
                           " if genetically linked with LoF variants in mmpL5 (epistasis).")
    } else return(drugsummary)
  } else return(drugsummary)
}

#' Epistasis override: eis promoter resistance mutations silenced by eis LoF
#'
#' eis promoter mutations cannot confer amikacin/kanamycin resistance if
#' genetically linked with a loss-of-function variant in the eis coding
#' region. When both are present (an upstream-region eis mutation with a
#' grade-1/2 confidence, plus a separate LoF-effect eis mutation), this
#' drops the eis mutations from consideration and recomputes the summary
#' from the sample's remaining mutations for this drug (or reports no
#' resistance-associated mutation if none remain), appending an explanatory
#' comment. Returns `drugsummary` unchanged if the epistasis condition
#' isn't met.
#'
#' @param drugsummary The drug's current summary text (from
#'   [top_mutation_conf()]).
#' @param drugmut The drug's mutation table (with `Gene`, `Effect`,
#'   `Resistance confidence`).
#' @param drug Drug code (unused here beyond call-site symmetry with the
#'   other `additional_rule_*` functions).
#' @param LoF_grade2 Loss-of-function config; `$effect` gives the SnpEff
#'   annotation terms treated as LoF.
#' @return The (possibly rewritten) summary text, with an epistasis comment
#'   appended when the override applies.
#' @noRd
additional_rule_AMK_KAN = function(drugsummary, drugmut, drug, LoF_grade2) {
  LoF_effect = LoF_grade2$effect
  if (sum(drugmut$Gene == "eis" & drugmut$Effect %in% LoF_effect) ==0)
    return(drugsummary)
  if (sum(drugmut$Gene == "eis" &
          drugmut$`Resistance confidence` %in% c("1) Assoc w R", "2) Assoc w R - Interim") &
          drugmut$Effect == "upstream_gene_variant")>0) {
    shortmut = drugmut[drugmut$Gene != "eis", ]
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

#' Override the PZA summary to intrinsic resistance for M. canettii isolates
#'
#' *M. canettii* is intrinsically resistant to pyrazinamide regardless of
#' any mutation found, so this overrides the PZA entry whenever the
#' sample's lineage classification identifies it as *canettii* (matched
#' loosely, tolerating repeated letters, against `lineage$\`Homolka
#' species\``).
#'
#' @param lineage This sample's lineage-classification row(s), with a
#'   `` `Homolka species` `` column.
#' @param drugsummary Named list (by drug) of summary text, expected to
#'   include a `"PZA"` entry.
#' @return `drugsummary` with `$PZA` overridden to `"intrinsically resistant
#'   (M. canettii)"` if the sample is *canettii*; unchanged otherwise.
#' @noRd
canetti_PZA_rule = function(lineage, drugsummary) {
  i = grep("canet+i+", lineage$`Homolka species`)
  if (length(i) > 0)
    drugsummary[["PZA"]] = "intrinsically resistant (M. canettii)"
  return(drugsummary)
}

#' Dispatch to the drug-specific summary-override rule, if any applies
#'
#' Only relevant when `drugsummary` already indicates resistance
#' ("conferring" or "high probability") - if it doesn't, there's nothing an
#' override rule would change. Dispatches by `drug`: INH ->
#' [additional_rule_INH()], MXF -> [additional_rule_MXF()], BDQ/CFZ ->
#' [additional_rule_BDQ_CFZ()], AMK/KAN -> [additional_rule_AMK_KAN()].
#' Other drugs have no additional rule and pass through unchanged.
#'
#' @param drugsummary The drug's current summary text.
#' @param drugmut The drug's mutation table.
#' @param drug Drug code, used to select which rule (if any) applies.
#' @param LoF_grade2 Loss-of-function config, passed through to the
#'   epistasis rules.
#' @return The (possibly rewritten) summary text.
#' @noRd
additional_rule = function(drugsummary, drugmut, drug, LoF_grade2) {
  # if (drug == "DLM")
  # return(additional_rule_DLM(drugsummary, drugmut, drug))
  x = grep("(conferring|high probability)", drugsummary, ignore.case = T)
  if (length(x) == 0) return(drugsummary)
  if (drug == "INH") return(additional_rule_INH(drugsummary, drugmut, drug))
  if (drug == "MXF") return(additional_rule_MXF(drugsummary, drugmut, drug))
  if (drug %in% c("BDQ", "CFZ")) return(additional_rule_BDQ_CFZ(drugsummary, drugmut, drug, LoF_grade2))
  if (drug %in% c("AMK", "KAN")) return(additional_rule_AMK_KAN(drugsummary, drugmut, drug, LoF_grade2))
  return(drugsummary)
}

#' Translate the single most-confident mutation grade into summary text
#'
#' Confidence grades sort lexically in confidence order (`"1) ..."` is most
#' confident, `"5) ..."` least), so the first element after sorting is the
#' strongest evidence available; this maps that grade code to its
#' human-readable summary sentence.
#'
#' @param mutation_conf Character vector of confidence-grade strings (e.g.
#'   `"1) Assoc w R"`).
#' @return A single summary sentence corresponding to the most confident
#'   grade present.
#' @noRd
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

#' Build the final susceptibility summary sentence for one drug
#'
#' Takes the most-confident mutation grade ([top_mutation_conf()]) and
#' applies any drug-specific override rule ([additional_rule()]) on top of
#' it.
#'
#' @param drugmut The drug's mutation table (from
#'   [get_drug_mutations_table()]), or `NULL` if no mutations were found.
#' @param drug Drug code.
#' @param LoF_grade2 Loss-of-function config, passed through to
#'   [additional_rule()].
#' @return `"No Mutation was found"` if `drugmut` is `NULL`; otherwise the
#'   (possibly rule-overridden) summary text.
#' @noRd
get_drug_summary = function(drugmut, drug, LoF_grade2) {
  if (is.null(drugmut)) return("No Mutation was found")
  drugsummary = top_mutation_conf(drugmut$`Resistance confidence`)
  drugsummary = additional_rule(drugsummary, drugmut, drug, LoF_grade2)
  return(drugsummary)
}

