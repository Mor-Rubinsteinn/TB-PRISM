
empty_region_table = data.frame(GeneID = character(), 
                                GeneName = character(),
                                From = numeric(),
                                To = numeric())


# parsing and correcting the information part of a vcf that was anntated with SnpEff.
# Mutations matching 'ignore_signature' are filtered out.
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
  vcftidy = vcfR::vcfR2tidy(vcf)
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

# Split the annotations of different alleles occurring at the same locus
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

# Getting the an annotation given by SNPeff and returning the
# variant type (e.g. the effect on the protein) 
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

# TAKE CARE OF dnaA UPSTREAM MUTATIONS IN THE END OF THE GENOME (dnaA IS AT THE BEGINING)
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

# Getting a string with the annotation of one mutation and parsing it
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

# Parsing the annotation and returning only one annotation from SnpEff output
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
    if (nchar(a$REF[i]) == 1) {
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
