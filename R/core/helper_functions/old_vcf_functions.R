####################################
# These helper functions are used for parsing the "info" part of a vcf file
####################################

# parsing the information part of a vcf.
# ignore_signature: variants that should be ignored. (for example, when 
# updating a catalog of mutations, we want to ignore mutations that are 
# already in the catalog).
parse_vcfinfo = function(vcf) {
  if (nrow(vcfR::getFIX(vcf)) == 0) return(NULL)
  
  vcftidy = vcfR::vcfR2tidy(vcf, info_only = T)
  vcfinfo = data.frame(vcftidy$fix)
  
  for (i in 1:length(vcfinfo)) {
    x = suppressWarnings(as.numeric(vcfinfo[[i]]))
    if (sum(is.na(x)) ==0)
      vcfinfo[[i]] = x
  }

  vcfinfo = uniform_names(vcfinfo)

  # Getting alleles' coverage and frequencies
  vcfinfo = add_freq_cov(vcfinfo)
  
  return(vcfinfo)
}


# parsing the information part of a vcf that was anntated with SnpEff.
# ignore_signature: variants that should be ignored. (for example, when 
# updating a catalog of mutations, we want to ignore mutations that are 
# already in the catalog).
parse_annotated_vcfinfo = function(vcf, 
                                   ignore_signature = character(), 
                                   res_region) {
  vcfinfo = parse_vcfinfo(vcf)
  if (is.null(vcfinfo)) return(NULL)
  
  vcfinfo = correct_vcfinfo(vcfinfo, 
                            ignore_signature = ignore_signature, 
                            res_region = res_region)
  
  # names of the annotation part
  vcftidy = vcfR::vcfR2tidy(vcf)
  infonames = vcftidy$meta$Description[vcftidy$meta$ID == "ANN"]
  infonames = strsplit(infonames, split = " +\\| +")[[1]]
  infonames[infonames == "Functional annotations: 'Allele"] = "Allele"
  # Parsing the annotation and returning only one annotation from SnpEff output
  ann = select_annotaion(vcfinfo$ANN, infonames, res_region=res_region)
  
  # Getting variant name in HGVS nomenclature
  ann$variant = get_variant(ann)
  
  vcfinfo = vcfinfo[names(vcfinfo) != "ANN"]
  vcfinfo = cbind(vcfinfo, ann)
  
  # correcting annotations for dnaA upstream variants
  vcfinfo = find_dnaA_upstream(vcfinfo) 
  
  # Annotating start codon loss:
  start_loss_ind = find_start_loss(vcfinfo$HGVS.c)
  if (length(start_loss_ind) >0)
    vcfinfo$Annotation[start_loss_ind] = "start_lost"
  
  return(vcfinfo)
}

# ignore_signature: variants that should not be corrected bur kept as is.
correct_vcfinfo = function(vcfinfo, ignore_signature = character(), res_region) {
  vcfinfo = uniform_names(vcfinfo)
  
  # Ignore T 761152 -> A mutation
  vcfinfo = ignore_761152(vcfinfo)
  
  # Splitting lines with multiple alleles into separate lines for each allele
  vcfinfo = split_alleles(vcfinfo)
  
  # If a locus has more than one allele in the sample, one of the alleles may 
  # already be present in the catalog, and still this locus will appear in 
  # the vcf file of new mutations. We do not want to add such alleles to the 
  # catalog or vcf file of new mutations.
  sample_signature = get_mutation_signature(vcfinfo)
  info1 = vcfinfo[sample_signature %in% ignore_signature, ]
  info2 = vcfinfo[!sample_signature %in% ignore_signature, ]
  
  # Splitting missense variants that replace more than one consecutive codons 
  # into separate variants, one for each codon
  info2 = split_consecutives(info2, res_region=res_region)
  vcfinfo = rbind(info2, info1)
  
  x = get_mutation_signature(vcfinfo)
  vcfinfo = vcfinfo[!duplicated(x), ]
  return(vcfinfo)
}

# Getting the information part of a SNPeff annotated vcf file.
# If there are more than one allele in the same locus, we split the line into
# separate lines for each allele
split_alleles = function(vcfinfo) {
  multiallele = grep(",", vcfinfo$ALT)
  if (length(multiallele) == 0) return(vcfinfo)
  for (i in rev(multiallele)) {
    a = vcfinfo[i,]
    if ("ANN" %in% names(a)) {
      ann = a$ANN
      a = a[names(a) != "ANN"]
    }
    splitcol =  grep(",", a)
    a = as.list(a)
    a[splitcol] = lapply(a[splitcol], function(x) strsplit(x, split = ",")[[1]])
    n = max(sapply(a, length))
    for (j in 1:(n-1)) {
      jcol = which(sapply(a, length) ==j)
      a[jcol] = lapply(a[jcol], function(x) c(x, rep(x[1], n-j)))
    }
    a = data.frame(a)
    if ("ANN" %in% names(vcfinfo)) {
      a = split_alleles_annotation(a, ann)
    } else
      for (j in 1:nrow(a)) a[j, ] = simplify_mutation(a[j, ])
    x = a$REF != a$ALT
    a = a[x, ]
    if (i == nrow(vcfinfo)) vcfinfo = rbind(vcfinfo[-i, ], a) else 
      if (i ==1) vcfinfo = rbind(a, vcfinfo[-i, ]) else
        vcfinfo = rbind(vcfinfo[1:(i-1), ], a, vcfinfo[(i+1):nrow(vcfinfo), ])
  }
  return(vcfinfo)
}

# Split the annotations of different alleles occurring at the same locus
split_alleles_annotation = function(a, ann) {
  allele = a$ALT  
  ref = a$REF
  ann = paste(",", ann, sep = "")
  for (j in 1:nrow(a)) a[j, ] = simplify_mutation(a[j, ])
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
  xinfo = sapply(1:length(allele), function(i) {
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

# Getting the information part of a SNPeff annotated vcf file and returning the
# variant type (e.g. the effect on the protein) 
get_variant = function(info) {
  x = info$HGVS.c
  x[nchar(info$HGVS.p) >0 & info$Annotation != "synonymous_variant"] = 
    info$HGVS.p[nchar(info$HGVS.p)>0  & info$Annotation != "synonymous_variant"]
  if ("HGVS.n" %in% names(info))
    x[info$Annotation =="non_coding_transcript_exon_variant"] = 
    info$HGVS.n[info$Annotation =="non_coding_transcript_exon_variant"]
  x[info$Annotation =="LoF"] = "LoF"
  return(paste(info$Gene_Name, x, sep = "_"))
}

# Splitting missense variants that replace more than one consecutive codons
# into separate variants, one for each codon
split_consecutives = function(vcfinfo, res_region) {
  
  vcfinfo = uniform_names(vcfinfo)

  ind = which(nchar(vcfinfo$REF) > 1 & nchar(vcfinfo$ALT) >1)
  if (length(ind) ==0) return(vcfinfo)
  for (i in rev(ind)) {
    # cat("\n", i , "\n")
    pos= vcfinfo$POS[i]
    ref = vcfinfo$REF[i]
    alt = vcfinfo$ALT[i]
    p = pos + 0:(nchar(ref)-1)
    poslist = numeric()
    genelist <- geneidlist <- reflist <- altlist <- character()
    j = which(res_region$From <= max(p) & res_region$To >= pos)
    j = j[!duplicated(res_region$GeneID[j])]
    if (length(j) ==0) next
    if (length(j) >= 1) {
      for (k in j) {
        if (res_region$GeneName[k] %in% c("rrl", "rrs")) next
        pk= p[p >= res_region$From[k] & p <= res_region$To[k]]
        posk = min(pk)
        refk = substring(ref, min(pk)-pos+1, max(pk)-pos+1)
        altk = substring(alt, min(pk)-pos+1, max(pk)-pos+1)
        if (length(grep("upstream", res_region$GeneID[k])) == 0) {
          gene_pos = sapply(pk, function(x) 
            get_gene_pos(x, res_region$GeneName[k], refk, altk))
          codon_n = ceiling(gene_pos/3)
          x = which(!duplicated(codon_n))
          if (length(x) > 1) {
            posk = pk[x]
            refk = sapply(1:length(x), function(m) 
              substring(refk, x[m], min(x[m+1]-1, length(pk), na.rm = T)))
            altk = sapply(1:length(x), function(m) 
              substring(altk, x[m], min(x[m+1]-1, length(pk), na.rm = T)))
          }
        }
        genelist = c(genelist, rep(res_region$GeneName[k], length(posk)))
        geneidlist = c(geneidlist, rep(res_region$GeneID[k], length(posk)))
        poslist = c(poslist, posk)
        reflist = c(reflist, refk)
        altlist = c(altlist, altk)
      }
      x = altlist != reflist
      poslist = poslist[x]
      altlist = altlist[x]
      reflist = reflist[x]
      genelist =genelist[x]
      geneidlist = geneidlist[x]
      if (length(poslist) > 1) {
        a = do.call("rbind", lapply(1:length(poslist), function(x) vcfinfo[i, ]))
        a$POS = poslist
        a$REF = reflist
        a$ALT = altlist
        a$Gene_ID = geneidlist
        a$Gene_Name = genelist
        for (j in 1:nrow(a)) a[j, ] = simplify_mutation(a[j, ])
        a = correct_variant(a)
        a$Allele = a$ALT
        a = a[names(vcfinfo)]
        if (i ==1) {
          if (i == nrow(vcfinfo)) vcfinfo = a else 
            vcfinfo = rbind(a, vcfinfo[-i, ])
        } else {
          if (i == nrow(vcfinfo)) 
            vcfinfo = rbind(vcfinfo[1:(nrow(vcfinfo)-1), ], a) else
              vcfinfo = rbind(vcfinfo[1:(i-1), ], a, vcfinfo[(i+1):nrow(vcfinfo), ])
        }
      }
    }
  }
  return(vcfinfo)
}


# TAKE CARE OF dnaA UPSTREAM MUTATIONS IN THE END OF THE GENOME (dnaA IS AT THE BEGINING)
find_dnaA_upstream = function(vcfinfo) {
  pos = lapply(1:nrow(vcfinfo), function(i)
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

correct_variant = function(a, res_region, h37rv) {
  a$HGVS.p = ""
  a$`cDNA.pos / cDNA.length` = ""
  a$`AA.pos / AA.length` = ""
  a$HGVS.c = ""
  if (! "Annotation" %in% names(a)) a$Annotation = ""
  if (! "Annotation_Impact" %in% names(a)) a$Annotation_Impact = ""
  for (i in 1:nrow(a)) {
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
      a$Gene_ID = gsub("_upstream", "", a$Gene_ID)
      a$Gene_Name = gsub("_upstream", "", a$Gene_Name)
    } else {
      geneseq = h37rv[[1]][res_region$From[j]:res_region$To[j]]
      if (res_region$Frame[j] <0) {
        geneseq = Biostrings::reverseComplement(geneseq)
        pos = res_region$To[j] - a$POS[i] - nchar(a$REF[i]) + 2
      } else {
        pos = a$POS[i] - res_region$From[j] +1
      }
      protseq = translate(geneseq)
      if (res_region$Frame[j] >0 )
        mutgeneseq = mutate_gene(geneseq, pos, a$REF[i], a$ALT[i]) else 
          mutgeneseq = mutate_gene(geneseq, pos, 
                                   as.character(
                                     Biostrings::reverseComplement(Biostrings::DNAString(a$REF[i]))), 
                                   as.character(
                                     Biostrings::reverseComplement(Biostrings::DNAString(a$ALT[i]))))
      mutprotseq = translate(mutgeneseq)
      codon_n = ceiling(pos/3)
      refaa = as.character(protseq[codon_n])
      if (refaa != "*") refaa = AMINO_ACID_CODE[refaa]
      altaa = as.character(mutprotseq[codon_n])
      if (altaa != "*") altaa = AMINO_ACID_CODE[altaa]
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
          a$Annotation_Impact = "MODERATE"
        }
        if (altaa == "*") {
          a$Annotation[i] = "stop_gained"  
          a$Annotation_Impact = "MODIFIER"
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
  a$variant = get_variant(a)
  return(a)
}

# Parsing the annotation and returning only one annotation from SnpEff output
select_annotaion = function(info, infonames, res_region) {
  info = strsplit(info, split = ",")
  info = lapply(info, strsplit, split = "\\|")
  
  info = lapply(info, function(annot) {
    annot[[1]][1] = gsub(".*ANN=", "", annot[[1]][1])
    # Remove warnings to get all annotations the same length
    annot = lapply(annot, function(x) {
      i = grep("^(WARNING|ERRORS|INFO)", x)
      if (length(i) >0)
        if (!all.equal(i, length(infonames))) stop("WARNING NOT IN THE END") else
          x = x[-i]
        return(x)
    })
    annot = sapply(1:length(annot[[1]]), function(i) sapply(annot, "[[", i))
    annot = data.frame(annot)
    names(annot) = infonames[-length(infonames)]
    # Taking only annotations involving genes in the resistance catalog
    gene_in_catalog = annot$Gene_Name %in% res_region$GeneName | 
      annot$Gene_ID %in% res_region$GeneID
    if (sum(gene_in_catalog))
      annot = annot[gene_in_catalog,]
    # Downstream mutations are bottom priority
    downstream = annot$Annotation == "downstream_gene_variant"
    if (sum (!downstream))
      annot = annot[!downstream,]
    # Ignoring upstream gene variant which are out of the scope of the defined 
    # upstream region
    upstream = annot$Annotation == "upstream_gene_variant"
    if (sum(upstream)) {
      dist = as.numeric(annot$Distance[upstream])
      usgene = annot$Gene_Name[upstream]
      x = sapply(1:sum(upstream), function(i) {
        j = which(res_region$GeneName == paste(usgene[i], "upstream", sep = "_"))
        if (length(j) == 0) return(FALSE)
        j = j[1]
        return(dist[i] <= res_region$To[j] - res_region$From[j] + 1)
      })
      if (sum(!upstream) >0 | sum(x) >0) {
        x = which(upstream)[!x]
        if (length(x) >0)
          annot = annot[-x, ]
      }
    }
    
    # Synonymous mutations are bottom priority
    synonymous = annot$Annotation == "synonymous_variant"
    if (sum (!synonymous))
      annot = annot[!synonymous,]
    return(annot[1, ])
  })
  info = do.call("rbind", info)
  return(info)
}

find_start_loss = function(HGVS.c) {
  ind = grep("^c.3G>[ACT]$", HGVS.c)
  ind = union(ind, grep("^c.2T>[ACG]$", HGVS.c))
  ind = union(ind, grep("^c.1[ATG]>C$", HGVS.c))
  return(ind)
}

# Adding alternative allele frequencies and position covers
add_freq_cov = function(vcfinfo) {
  if (class(vcfinfo$AO)=="character") {
    ao = strsplit(vcfinfo$AO, split = ",")
    ao = lapply(ao, as.numeric)
    vcfinfo$COV = vcfinfo$RO + sapply(ao, sum)
    vcfinfo$FREQ = sapply(1:nrow(vcfinfo), function(i) {
      freq = ao[[i]]/vcfinfo$COV[i]
      return(paste(freq, collapse = ","))
    })
  } else {
    vcfinfo$COV = vcfinfo$RO + vcfinfo$AO
    vcfinfo$FREQ = vcfinfo$AO/vcfinfo$COV
  }
  return(vcfinfo)
}
