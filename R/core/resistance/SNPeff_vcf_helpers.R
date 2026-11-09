
empty_region_table = data.frame(GeneID = character(), 
                                GeneName = character(),
                                From = numeric(),
                                To = numeric())


#' Parse and correct the info fields of a SnpEff-annotated vcf
#'
#' Parses the vcf's fixed/info columns ([parse_vcfinfo()]), applies the
#' shared artefact/multi-allele/multi-codon corrections
#' ([correct_vcfinfo()]), then parses SnpEff's `ANN` annotation field
#' (picking one annotation per mutation, see [get_annotation()]) and derives
#' each mutation's HGVS-style `variant` string ([get_variant_type()]).
#' Finally applies two annotation fix-ups: dnaA upstream mutations that wrap
#' around the end of the circular genome ([find_dnaA_upstream()]), and
#' correcting SnpEff's `Annotation` to `"start_lost"` for mutations at the
#' start codon that SnpEff itself doesn't flag as such.
#'
#' @param vcf A `vcfR` object of SnpEff-annotated mutations.
#' @param res_region Resistance-region coordinate table, used both for
#'   corrections and for selecting the most relevant annotation per
#'   mutation.
#' @param ignore_signature Character vector of mutation signatures (see
#'   [get_mutation_signature()]) to leave uncorrected/as-is.
#' @param h37rv The H37Rv reference genome.
#' @return A data.frame of one row per mutation with the vcf's original
#'   columns (minus `ANN`) plus the parsed annotation columns and a
#'   `variant` column; `NULL` if [parse_vcfinfo()] finds no mutations.
#' @noRd
parse_annotated_vcfinfo = function(vcf,
                                   res_region = empty_region_table,
                                   ignore_signature = character(), 
                                   h37rv) {
  vcfinfo = parse_vcfinfo(vcf)
  if (is.null(vcfinfo)) return(NULL)
  
  vcfinfo = correct_vcfinfo(vcfinfo, 
                            ignore_signature = ignore_signature, 
                            res_region, 
                            h37rv)
  
  # names of the annotation part
  vcftidy = vcfR::vcfR2tidy(vcf, verbose=FALSE)
  infonames = vcftidy$meta$Description[vcftidy$meta$ID == "ANN"]
  infonames = strsplit(infonames, split = " +\\| +")[[1]]
  infonames[infonames == "Functional annotations: 'Allele"] = "Allele"
  
  # Parsing the annotations given by SNPeff and returning only one annotation 
  # for each mutation
  ann = get_annotation(vcfinfo$ANN, infonames, res_region)
  
  # Getting variant type in HGVS nomenclature
  ann$variant = get_variant_type(ann)
  
  vcfinfo = vcfinfo[names(vcfinfo) != "ANN"]
  vcfinfo = cbind(vcfinfo, ann)
  
  # correcting annotations for dnaA upstream variants
  vcfinfo = find_dnaA_upstream(vcfinfo, res_region) 
  
  # Annotating start codon loss:
  start_loss_ind = find_start_loss(vcfinfo$HGVS.c)
  if (length(start_loss_ind) >0)
    vcfinfo$Annotation[start_loss_ind] = "start_lost"
  
  return(vcfinfo)
}

#' Split a shared SnpEff `ANN` string across multiple alleles at one locus
#'
#' When a locus has more than one alternative allele, SnpEff writes a single
#' comma-separated `ANN` string covering annotations for every allele; this
#' locates the sub-string belonging to each allele in `a` (after simplifying
#' each row to its minimal representation via [simplify_mutation()]) and
#' assigns it back as that row's own `ANN` value.
#'
#' @param a A data.frame with one row per allele already split out of the
#'   original multi-allele vcf row (see [split_alleles()]).
#' @param ann The original, shared `ANN` annotation string covering all of
#'   `a`'s alleles.
#' @return `a` with an `ANN` column added, holding each row's own portion
#'   of the annotation string.
#' @noRd
split_alleles_annotation <- function(a, ann) {
  allele <- a$ALT  
  ref = a$REF
  ann = paste(",", ann, sep = "")
  for (j in seq_len(nrow(a))) a[j, ] = simplify_mutation(a[j, ])
  allelepoint= lapply(allele, function(x) {
    g = gregexpr(paste(",", x, "\\|", sep = ""), ann)[[1]]
    g[g>0]
  })
  allelepoint= sort(unlist(allelepoint))
  if (length(allelepoint) == 0) stop()
  xinfo = sapply(allelepoint, function(point1) {
    if (point1 == max(allelepoint))  
      return(substring(ann, point1, nchar(ann))) else {
        point2 = min(allelepoint[allelepoint> point1])
        return(substring(ann, point1, point2-1))
      }
  })
  xinfo = sapply(seq_len(length(allele)), function(i) {
    myallele = allele[i]
    ann = xinfo[grep(paste("^,", myallele, "\\|", sep = ""), xinfo)]
    ann = gsub(paste("^,", myallele, "\\|", sep = ""), paste(",", a$ALT[i], "\\|", sep = ""), ann)
    ann = paste(ann, collapse = "")
    ann = gsub("^,", "", ann)
    return(ann)
  })
  a$ANN = xinfo
  return(a)
}

#' Build a `"<gene>_<change>"` HGVS-style variant string from an annotation
#'
#' Prefers the protein-level change (`HGVS.p`, e.g. `p.Ser441Leu`) when
#' available and the mutation isn't synonymous; falls back to the
#' nucleotide-level change (`HGVS.c`) for synonymous mutations or when no
#' protein change is given, and to the transcript-level change (`HGVS.n`)
#' for non-coding-transcript variants. Loss-of-function mutations are
#' simply labelled `"LoF"`.
#'
#' @param info A data.frame of parsed annotation rows with `Gene_Name`,
#'   `HGVS.c`, `HGVS.p`, `Annotation` columns (and optionally `HGVS.n`).
#' @return A character vector, `"<Gene_Name>_<change>"` per row.
#' @noRd
get_variant_type = function(info) {
  x = info$HGVS.c
  x[nchar(info$HGVS.p) >0 & info$Annotation != "synonymous_variant"] = 
    info$HGVS.p[nchar(info$HGVS.p)>0  & info$Annotation != "synonymous_variant"]
  if ("HGVS.n" %in% names(info))
    x[info$Annotation =="non_coding_transcript_exon_variant"] = 
    info$HGVS.n[info$Annotation =="non_coding_transcript_exon_variant"]
  x[info$Annotation =="LoF"] = "LoF"
  return(paste(info$Gene_Name, x, sep = "_"))
}

#' Re-annotate mutations near the genome end as dnaA-upstream variants
#'
#' The H37Rv genome is circular and `dnaA` sits at its very beginning, so
#' its upstream region wraps around to the genome's end - SnpEff, working
#' linearly, doesn't recognize mutations there as dnaA-upstream. This finds
#' mutations overlapping the configured `dnaA_upstream` region (by genomic
#' position) and manually rewrites their annotation columns (`Gene_ID`,
#' `Gene_Name`, `Annotation`, `Feature_Type`, `Feature_ID`,
#' `Transcript_BioType`, `HGVS.c`, `variant`, `Distance`) to describe them
#' as `dnaA` upstream variants, with position measured relative to dnaA's
#' start (genomic position 4411532).
#'
#' @param vcfinfo A data.frame of parsed/annotated mutations with `POS`,
#'   `REF` and the annotation columns listed above.
#' @param res_region Resistance-region coordinate table, used to find the
#'   `dnaA_upstream` region's bounds.
#' @return `vcfinfo` with dnaA-upstream-wraparound rows re-annotated;
#'   unchanged if none are found.
#' @noRd
find_dnaA_upstream = function(vcfinfo, res_region = empty_region_table) {
  pos = lapply(seq_len(nrow(vcfinfo)), function(i)
    vcfinfo$POS[i] + 0:(nchar(vcfinfo$REF[i])-1))
  ind = which(sapply(pos, function(p) 
    any(p >= res_region$From[res_region$GeneName=="dnaA_upstream"][1])))
  if (length(ind) == 0) return(vcfinfo)
  vcfinfo$Gene_ID[ind] = "Rv0001"
  vcfinfo$Gene_Name[ind] = "dnaA"
  vcfinfo$Annotation[ind] = "upstream_gene_variant"
  vcfinfo$Feature_Type[ind] = "transcript"
  vcfinfo$Feature_ID[ind] = "CCP42723"
  vcfinfo$Transcript_BioType[ind] = "protein_coding"
  relative_pos = vcfinfo$POS[ind] - 4411532 -1
  vcfinfo$HGVS.c[ind] = paste("c.", relative_pos, vcfinfo$REF[ind], ">", 
                              vcfinfo$ALT[ind], sep = "")
  vcfinfo$variant[ind] = paste("dnaA", vcfinfo$HGVS.c[ind], sep = "_")
  vcfinfo$Distance[ind] = -relative_pos
  return(vcfinfo)
}

#' Parse and select one SnpEff annotation per mutation
#'
#' @param annotation_strings Character vector of raw `ANN` field values, one
#'   per mutation.
#' @param infonames Column names for the annotation sub-fields (parsed from
#'   the vcf header's `ANN` description).
#' @param res_region Resistance-region coordinate table, used to prioritize
#'   which of a mutation's (possibly several) gene annotations to keep - see
#'   [select_annotaion()].
#' @return A data.frame with one row per mutation and one column per
#'   `infonames` entry.
#' @noRd
get_annotation = function(annotation_strings,
                          infonames,
                          res_region = empty_region_table) {
  # Going over mutation by mutation
  annotation = lapply(annotation_strings, function(annotation_string) {
    mut_annot = parse_annotation(annotation_string, 
                                 infonames = infonames)
    # For the same mutation there may be several annotation, relative to several
    # genes. Choosing the most relevant one:
    mut_annot = select_annotaion(mut_annot, infonames, res_region)
  })
  return(do.call("rbind", annotation))
}

#' Parse one mutation's raw `ANN` field into a data.frame of annotations
#'
#' A single mutation can have several possible annotations (e.g. relative
#' to different overlapping genes/transcripts); this splits the raw
#' comma-separated `ANN` string into one row per possible annotation, and
#' each of those into its pipe-separated sub-fields. Trailing
#' WARNING/ERROR/INFO messages that SnpEff sometimes appends are stripped
#' so every row ends up the same length.
#'
#' @param annotation_string One mutation's raw `ANN` field value.
#' @param infonames Column names for the annotation sub-fields, in the
#'   order SnpEff writes them.
#' @return A data.frame with one row per possible annotation for this
#'   mutation, columns named from `infonames`.
#' @noRd
parse_annotation = function(annotation_string, infonames) {
  # Splitting into different possible annotations (with respect to different genes)
  mut_annot = strsplit(annotation_string, split = ",")[[1]]
  # Splitting each possible annotations to its information parts
  mut_annot = strsplit(mut_annot, split = "\\|")

  mut_annot[[1]][1] = gsub(".*ANN=", "", mut_annot[[1]][1])
  
  # Remove warnings to get all annotations the same length
  mut_annot = lapply(mut_annot, function(x) {
    i = grep("^(WARNING|ERRORS|INFO)", x)
    if (length(i) >0)
      if (!all.equal(i, length(infonames))) stop("WARNING NOT IN THE END") else
        x = x[-i]
      return(x)
  })
  
  # From list to data.frame:
  mut_annot = sapply(seq_len(length(mut_annot[[1]])), function(i)
    sapply(mut_annot, "[[", i))
  mut_annot = data.frame(mut_annot)
  
  # Names of data.frame variables
  names(mut_annot) = infonames[seq_len(length(mut_annot))]

  return(mut_annot)  
}

#' Pick the single most relevant SnpEff annotation for one mutation
#'
#' A mutation can have several candidate annotations (relative to different
#' genes/effects); this filters them down to one, in priority order:
#' annotations for genes in the resistance catalog are preferred over
#' others (if any exist); among those, `downstream_gene_variant` is bottom
#' priority; `upstream_gene_variant` annotations are deprioritized *unless*
#' they fall within the gene's configured upstream region distance; and
#' `synonymous_variant` is deprioritized below any non-synonymous
#' annotation. Whatever remains after these filters, the first row is kept.
#'
#' @param mut_annot A data.frame of candidate annotations for one mutation
#'   (from [parse_annotation()]).
#' @param infonames Column names for the annotation sub-fields (unused
#'   directly here, passed through for signature consistency).
#' @param res_region Resistance-region coordinate table, used for the
#'   gene-relevance and upstream-distance checks.
#' @return A single-row data.frame: the selected annotation.
#' @noRd
select_annotaion = function(mut_annot,
                            infonames,
                            res_region = empty_region_table) {
    
  # Taking only annotations involving genes in the resistance catalog
  res_gene = mut_annot$Gene_Name %in% res_region$GeneName | 
    mut_annot$Gene_ID %in% res_region$GeneID
  if (any(res_gene))
    mut_annot = mut_annot[res_gene,]
    
  # Downstream mutations are bottom priority
  downstream = mut_annot$Annotation == "downstream_gene_variant"
  if (any (!downstream))
    mut_annot = mut_annot[!downstream,]
  
  # Upstream gene variant which are out of the scope of the defined 
  # upstream region are second bottom priority
  upstream = mut_annot$Annotation == "upstream_gene_variant"
  if (any(upstream)) {
    dist = as.numeric(mut_annot$Distance[upstream])
    usgene = mut_annot$Gene_Name[upstream]
    x = sapply(seq_len(sum(upstream)), function(i) {
      j = which(res_region$GeneName == paste(usgene[i], "upstream", sep = "_"))
      if (length(j) == 0) return(FALSE)
      j = j[1]
      return(dist[i] <= res_region$To[j] - res_region$From[j] + 1)
    })
    if (any(!upstream) | any(x)) {
      x = which(upstream)[!x]
      if (length(x) >0)
        mut_annot = mut_annot[-x, ]
    }
  }
  
  # Synonymous mutations are third bottom priority
  synonymous = mut_annot$Annotation == "synonymous_variant"
  if (any(!synonymous))
    mut_annot = mut_annot[!synonymous,]

  # Choosing the first annotation of the remaining ones:
  return(mut_annot[1, ])
 }

#' Recompute HGVS annotation for mutations SnpEff annotated poorly
#'
#' Used for mutations that need their own from-scratch annotation (e.g.
#' after being split into single-codon pieces by [split_consecutives()],
#' where SnpEff's original annotation no longer applies). For each row,
#' finds the gene it falls in via `Gene_ID`; `rrl`/`rrs` (rRNA genes) are
#' skipped (no protein/codon math applies). For an upstream region, this
#' just recomputes the distance and marks it `upstream_gene_variant`,
#' rewriting `Gene_ID`/`Gene_Name` back to the base gene name (stripping the
#' `_upstream` suffix used for coordinate lookup). For a coding region, this
#' translates both the reference and mutated gene sequence (reverse
#' complementing first for minus-strand genes) to derive the affected codon
#' and its reference/alternative amino acids, then classifies the effect as
#' `synonymous_variant`, `stop_retained_variant`, `stop_lost`, or
#' `stop_gained` as appropriate, and builds the `HGVS.p`/`HGVS.c` strings.
#'
#' @param a A data.frame of mutation rows needing (re-)annotation, with
#'   `Gene_ID`, `POS`, `REF`, `ALT` columns.
#' @param res_region Resistance-region coordinate table (gene
#'   position/frame lookup).
#' @param h37rv The H37Rv reference genome.
#' @return `a`, sorted by `POS`, with the HGVS/Annotation columns
#'   recomputed and a `variant` column added; rows with an empty `REF`
#'   (unresolvable) are dropped.
#' @noRd
correct_variant_type = function(a,
                                res_region = empty_region_table,
                                h37rv) {
  a$HGVS.p = ""
  a$`cDNA.pos / cDNA.length` = ""
  a$`AA.pos / AA.length` = ""
  a$HGVS.c = ""
  if (! "Annotation" %in% names(a)) a$Annotation = ""
  if (! "Annotation_Impact" %in% names(a)) a$Annotation_Impact = ""
  for (i in seq_len(nrow(a))) {
    j = which(res_region$GeneID == a$Gene_ID[i])[1]
    if (length(j) == 0) next
    if (res_region$GeneName[j] %in% c("rrl", "rrs")) next
    if (length(grep("upstream", res_region$GeneName[j])) > 0)  {
      if (res_region$Frame[j] <0) {
        pos = res_region$From[j] - a$POS[i] - nchar(a$REF[i])
      } else {
        pos = a$POS[i] - res_region$To[j] -1
      }
      a$Annotation[i] = "upstream_gene_variant"
      a$Gene_ID[i] = gsub("_upstream", "", a$Gene_ID[i])
      a$Gene_Name[i] = gsub("_upstream", "", a$Gene_Name[i])
    } else {
      geneseq = h37rv[[1]][res_region$From[j]:res_region$To[j]]
      if (res_region$Frame[j] <0) {
        geneseq = Biostrings::reverseComplement(geneseq)
        pos = res_region$To[j] - a$POS[i] - nchar(a$REF[i]) + 2
      } else {
        pos = a$POS[i] - res_region$From[j] +1
      }
      protseq = Biostrings::translate(geneseq)
      if (res_region$Frame[j] >0 )
        mutgeneseq = mutate_gene(geneseq, pos, a$REF[i], a$ALT[i]) else 
          mutgeneseq = mutate_gene(geneseq, pos, 
                                   as.character(
                                     Biostrings::reverseComplement(Biostrings::DNAString(a$REF[i]))), 
                                   as.character(
                                     Biostrings::reverseComplement(Biostrings::DNAString(a$ALT[i]))))
      mutprotseq = Biostrings::translate(mutgeneseq)
      codon_n = ceiling(pos/3)
      refaa = as.character(protseq[codon_n])
      if (refaa != "*") refaa = Biostrings::AMINO_ACID_CODE[refaa]
      altaa = as.character(mutprotseq[codon_n])
      if (altaa != "*") altaa = Biostrings::AMINO_ACID_CODE[altaa]
      a$HGVS.p[i] = paste("p.",refaa, codon_n, altaa, sep = "")
      a$`cDNA.pos / cDNA.length`[i] = gsub("^[0-9]+", pos, a$`cDNA.pos / cDNA.length`[i])
      
      a$`AA.pos / AA.length`[i] = gsub("^[0-9]+", codon_n, a$`AA.pos / AA.length`[i])
      a$HGVS.p[i] = paste("p.",refaa, codon_n, altaa, sep = "")
      if (refaa == altaa) {
        if (refaa == "*") a$Annotation[i] =  "stop_retained_variant" else
          a$Annotation[i] = "synonymous_variant"
        a$Annotation_Impact[i] = "LOW"
      } else {
        if (refaa == "*") {
          a$Annotation[i] = "stop_lost"  
          a$Annotation_Impact[i] = "MODERATE"
        }
        if (altaa == "*") {
          a$Annotation[i] = "stop_gained"  
          a$Annotation_Impact[i] = "MODIFIER"
        }
      }
    }
    a$HGVS.c[i] = paste("c.", pos, sep = "")
    if (nchar(a$REF[i]) == nchar(a$ALT[i])) {
      if (res_region$Frame[j] >0 )
        a$HGVS.c[i] = paste(a$HGVS.c[i], a$REF[i], ">", a$ALT[i], sep = "") else
          a$HGVS.c[i] = paste(a$HGVS.c[i], 
                              as.character(Biostrings::reverseComplement(
                                Biostrings::DNAString(a$REF[i]))),
                              ">", as.character(
                                Biostrings::reverseComplement(
                                  Biostrings::DNAString(a$ALT[i]))), sep = "")
    } else {
      a$HGVS.c[i] = paste(a$HGVS.c[i], "_", pos+nchar(a$REF[i])-1, "del", sep = "")
      if (res_region$Frame[j] >0 ) 
        a$HGVS.c[i] = paste(a$HGVS.c[i], a$REF[i],  "del", a$ALT[i], sep = "") else 
          a$HGVS.c[i] = paste(a$HGVS.c[i], 
                              as.character(
                                Biostrings::reverseComplement(
                                  Biostrings::DNAString(a$REF[i]))),
                              "ins", as.character(
                                Biostrings::reverseComplement(
                                  Biostrings::DNAString(a$ALT[i]))), sep = "")
    }
  }
  a = a[order(a$POS), ]
  a = a[nchar(a$REF) >0, ]
  a$`CDS.pos / CDS.length` = a$`cDNA.pos / cDNA.length`
  a$variant = get_variant_type(a)
  return(a)
}
