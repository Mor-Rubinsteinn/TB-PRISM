####################################
# These helper functions are used for parsing the "info" part of a vcf file
####################################

empty_region_table = data.frame(GeneID = character(),
                                GeneName = character(),
                                From = numeric(),
                                To = numeric())

# parsing the information part of a vcf.
# updating a catalog of mutations, we want to ignore mutations that are
# already in the catalog).
parse_vcfinfo = function(vcf) {
  x = vcfR::getFIX(vcf)
  if (is.character(x))
    x = data.frame(t(x))
  if (length(x) ==0 || nrow(x) == 0)
    return(NULL)

  vcftidy = vcfR::vcfR2tidy(vcf, info_only = T)
  vcfinfo = data.frame(vcftidy$fix)

  for (i in seq_len(length(vcfinfo))) {
    x = suppressWarnings(as.numeric(vcfinfo[[i]]))
    if (all(!is.na(x)))
      vcfinfo[[i]] = x
  }
  # Getting alleles' coverage and frequencies
  vcfinfo = add_freq_cov(vcfinfo)

  return(vcfinfo)
}

# ignore_signature: variants that should not be corrected but kept as is.
correct_vcfinfo = function(vcfinfo,
                           ignore_signature = character(),
                           res_region = empty_region_table,
                           h37rv) {

  # Ignore T 761152 -> A mutation
  vcfinfo = ignore_761152(vcfinfo)

  # Correct frame shift at the 3' end of fbiC
  vcfinfo = correct_fbiC_Ala855fs_freq(vcfinfo)

  # Splitting lines with multiple alleles into separate lines for each allele
  vcfinfo = split_alleles(vcfinfo)

  # Making sure we correct only mutations not appearing in ignore_signature
  sample_signature = get_mutation_signature(vcfinfo)
  info1 = vcfinfo[sample_signature %in% ignore_signature, ]
  info2 = vcfinfo[!sample_signature %in% ignore_signature, ]

  # Splitting missense variants that replace more than one consecutive codons
  # into separate variants, one for each codon
  info2 = split_consecutives(info2,
                             res_region,
                             h37rv)
  vcfinfo = rbind(info2, info1)

  # Checking that after splitting multi-allels and consecutive codons,
  # the frequency and coverage are legit
  check_cov_freq(vcfinfo)

  x = get_mutation_signature(vcfinfo)
  vcfinfo = vcfinfo[!duplicated(x), ]
  return(vcfinfo)
}

# Getting the information part of a vcf file.
# If there are more than one allele in the same locus, we split the line into
# separate lines for each allele
split_alleles <- function(vcfinfo) {
  multiallele <- grep(",", vcfinfo$ALT)
  if (length(multiallele) == 0) return(vcfinfo)
  for (i in rev(multiallele)) {
    a <- vcfinfo[i,]
    if ("ANN" %in% names(a)) {
      ann <- a$ANN
      a <- a[names(a) != "ANN"]
    }
    splitcol <-  grep(",", a)
    a <- as.list(a)
    a[splitcol] <- lapply(a[splitcol], function(x) strsplit(x, split = ",")[[1]])
    n <- max(sapply(a, length))
    for (j in seq_len(n-1)) {
      jcol <- which(sapply(a, length) == j)
      a[jcol] <- lapply(a[jcol], function(x) c(x, rep(x[1], n-j)))
    }
    a <- data.frame(a)
    if ("ANN" %in% names(vcfinfo)) {
      a <- split_alleles_annotation(a, ann)
    } else
      for (j in seq_len(nrow(a))) a[j, ] <- simplify_mutation(a[j, ])
    x <- a$REF != a$ALT
    a <- a[x, ]
    if (i == nrow(vcfinfo)) vcfinfo <- rbind(vcfinfo[-i, ], a) else
      if (i ==1) vcfinfo <- rbind(a, vcfinfo[-i, ]) else
        vcfinfo <- rbind(vcfinfo[seq_len(i-1), ], a, vcfinfo[(i+1):nrow(vcfinfo), ])
  }
  return(vcfinfo)
}

# Splitting missense variants that replace more than one consecutive codons
# into separate variants, one for each codon.
split_consecutives = function(vcfinfo,
                              res_region = empty_region_table,
                              h37rv) {
  ind = which(nchar(vcfinfo$REF) > 1 & nchar(vcfinfo$ALT) >1)
  if (length(ind) ==0) return(vcfinfo)


  for (i in rev(ind)) {
    # cat("\n", i , "\n")
    pos = vcfinfo$POS[i]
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
        pk = p[p >= res_region$From[k] & p <= res_region$To[k]]
        posk = min(pk)
        refk = substring(ref, min(pk)-pos+1, max(pk)-pos+1)
        altk = substring(alt, min(pk)-pos+1, max(pk)-pos+1)
        if (length(grep("upstream", res_region$GeneID[k])) == 0) {
          gene_pos = sapply(pk, function(x)
            get_gene_pos(x, refk, altk, res_region[k, ]))
          codon_n = ceiling(gene_pos/3)
          x = which(!duplicated(codon_n))
          if (length(x) > 1) {
            posk = pk[x]
            refk = sapply(seq_len(length(x)), function(m)
              substring(refk, x[m], min(x[m+1]-1, length(pk), na.rm = T)))
            altk = sapply(seq_len(length(x)), function(m)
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
        a = do.call("rbind", lapply(seq_len(length(poslist)), function(x) vcfinfo[i, ]))
        a$POS = poslist
        a$REF = reflist
        a$ALT = altlist
        a$Gene_ID = geneidlist
        a$Gene_Name = genelist
        for (j in seq_len(nrow(a))) a[j, ] = simplify_mutation(a[j, ])
        a = correct_variant_type(a, res_region, h37rv)
        a = a[names(vcfinfo)]
        if (i ==1) {
          if (i == nrow(vcfinfo)) vcfinfo = a else
            vcfinfo = rbind(a, vcfinfo[-i, ])
        } else {
          if (i == nrow(vcfinfo))
            vcfinfo = rbind(vcfinfo[seq_len(nrow(vcfinfo)-1), ], a) else
              vcfinfo = rbind(vcfinfo[seq_len(i-1), ], a, vcfinfo[(i+1):nrow(vcfinfo), ])
        }
      }
    }
  }
  return(vcfinfo)
}

# Getting a sequence of a gene, the position in the gene, the reference and the
# alternative allele, and returning the sequence of the gene with the alternative allele.
mutate_gene = function(geneseq, pos, ref, alt) {
  if (pos == 1) seq1 = character() else
    seq1 = as.character(geneseq[seq_len(pos-1)])
  x = pos + nchar(ref) -1
  if (x > length(geneseq))
    stop("reference allele stretches beyond gene length")
  if (x == length(geneseq)) seq2 = "" else
    seq2 = as.character(geneseq[(x+1):length(geneseq)])
  mutgeneseq = paste(seq1, alt, seq2, sep = "")
  return(Biostrings::DNAString(mutgeneseq))
}

find_start_loss = function(HGVS.c) {
  ind = grep("^c.3G>[ACT]$", HGVS.c)
  ind = union(ind, grep("^c.2T>[ACG]$", HGVS.c))
  ind = union(ind, grep("^c.1[ATG]>C$", HGVS.c))
  return(ind)
}

# Adding alternative allele frequencies and position covers
add_freq_cov = function(vcfinfo) {
  if (inherits(vcfinfo$AO, "character")) {
    ao = strsplit(vcfinfo$AO, split = ",")
    ao = lapply(ao, as.numeric)
    vcfinfo$COV = vcfinfo$RO + sapply(ao, sum)
    vcfinfo$FREQ = sapply(seq_len(nrow(vcfinfo)), function(i) {
      freq = ao[[i]]/vcfinfo$COV[i]
      return(paste(freq, collapse = ","))
    })
  } else {
    vcfinfo$COV = vcfinfo$RO + vcfinfo$AO
    vcfinfo$FREQ = vcfinfo$AO/vcfinfo$COV
  }
  return(vcfinfo)
}

# Checking that after splitting multi-allels and consecutive codons,
# the frequency and coverage are legit
check_cov_freq = function(vcfinfo) {
  pos = lapply(seq_len(nrow(vcfinfo)), function(i)
    vcfinfo$POS[i] + 0:nchar(vcfinfo$REF[i]))
  for (i in seq_len(nrow(vcfinfo))) {
    j = which(sapply(pos, function(x) any(x %in% pos[[i]])))
    if (!all(vcfinfo$COV[i] == vcfinfo$COV[j]))
      stop(paste("Position", paste(pos[[i]], collapse = ","),
                 "appears multiple times with different coverages"))
    freq = sum(as.numeric(vcfinfo$FREQ[j]))
    if (freq - 1 > 0.05)
      stop(paste("The sum of frequencies of all alelles in position",
                 paste(pos[[i]], collapse = ","), "is greater than 1"))
  }
}

