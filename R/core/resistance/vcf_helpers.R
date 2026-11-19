####################################
# These helper functions are used for parsing the "info" part of a vcf file
####################################

#' Parse a vcfR object's fixed columns and info fields into a data.frame
#'
#' Reads the fixed vcf columns via `vcfR::getFIX()` and the tidy info
#' fields via `vcfR::vcfR2tidy()`, coercing any column that is fully
#' numeric to a numeric type. Also computes per-row coverage and allele
#' frequency (see [add_freq_cov()]).
#'
#' @param vcf A `vcfR` object.
#' @return A data.frame of one row per vcf record with `COV`/`FREQ` columns
#'   added; `NULL` if `vcf` has no records.
#' @noRd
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

#' Apply the shared set of corrections to a parsed vcf info table
#'
#' Runs, in order: two known-artefact frequency corrections
#' ([ignore_761152()], [correct_fbiC_Ala855fs_freq()]); splitting
#' multi-allele rows into one row per allele ([split_alleles()]); splitting
#' missense variants spanning more than one codon into one variant per codon
#' ([split_consecutives()], applied only to mutations *not* in
#' `ignore_signature`); a sanity check that post-split coverage/frequency
#' values are still consistent ([check_cov_freq()]); and de-duplication by
#' mutation signature.
#'
#' @param vcfinfo A parsed vcf info data.frame (e.g. from
#'   [parse_vcfinfo()]).
#' @param ignore_signature Mutation signatures (see
#'   [get_mutation_signature()]) that should be kept as-is, skipping the
#'   consecutive-codon-splitting correction (already-known/catalogued
#'   mutations don't need to be split for the purpose these corrections
#'   serve).
#' @param res_region Resistance-region coordinate table.
#' @param h37rv The H37Rv reference genome.
#' @return The corrected, de-duplicated vcf info data.frame.
#' @noRd
correct_vcfinfo = function(vcfinfo,
                           ignore_signature = character(),
                           res_region = empty_region_table,
                           h37rv) {

  # .allele_group: one unique value per distinct allele call, before any
  # splitting - see check_cov_freq()'s own comment for why this exists and
  # is checked, not summed, there. split_consecutives() preserves this
  # (and every other column) unchanged across the sibling rows it creates
  # from one call, by construction (it duplicates the whole row and only
  # overwrites POS/REF/ALT/Gene_ID/Gene_Name) - only split_alleles() needs
  # to assign fresh values explicitly, since its whole job is to turn one
  # row into several *distinct* alleles. Dropped again below, after
  # check_cov_freq() - purely internal bookkeeping, never meant to leak
  # into the returned table.
  vcfinfo$.allele_group = seq_len(nrow(vcfinfo))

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
  vcfinfo$.allele_group = NULL

  x = get_mutation_signature(vcfinfo)
  vcfinfo = vcfinfo[!duplicated(x), ]
  return(vcfinfo)
}

#' Split multi-allele vcf rows into one row per allele
#'
#' A vcf row with `ALT` like `"A,T"` represents two alternative alleles at
#' the same locus; this expands each such row into one row per allele,
#' splitting every comma-separated column in step (recycling shorter ones
#' where needed) and, for annotated vcfs, delegating the `ANN` field split
#' to [split_alleles_annotation()]. Each resulting row is reduced to its
#' minimal representation via [simplify_mutation()], and rows where the
#' (possibly-trimmed) `REF`/`ALT` end up identical are dropped.
#'
#' @param vcfinfo A parsed vcf info data.frame.
#' @return `vcfinfo` with every multi-allele row replaced by one row per
#'   allele; unchanged if no row has a comma in `ALT`.
#' @noRd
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
    # Each of these n rows is now a genuinely distinct allele (not a
    # sibling piece of the same call, unlike split_consecutives()'s later
    # splitting) - giving each its own .allele_group value, instead of
    # letting the generic recycling above just repeat the original row's
    # single value onto all of them, is what lets check_cov_freq() later
    # tell "two different alleles overlapping this position" (sum their
    # frequencies) apart from "two pieces of the same allele overlapping
    # this position" (don't).
    if (".allele_group" %in% names(a))
      a$.allele_group = paste(a$.allele_group, seq_len(nrow(a)), sep = "_")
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
#' Split a multi-nucleotide missense call into one variant per codon
#'
#' A single vcf record can span a `REF`/`ALT` of more than one nucleotide
#' each (e.g. a 3-base substitution covering one whole codon, or more).
#' Rather than reporting that as one combined change, this locates each
#' affected codon within its gene and emits one variant per codon that
#' actually differs between `REF` and `ALT` (a codon whose translation ends
#' up unchanged is dropped) - re-annotating each split-out variant from
#' scratch via [correct_variant_type()], since SnpEff's original annotation
#' described the whole multi-base span, not the individual codons. Rows
#' spanning more than one gene are handled per-gene; `rrl`/`rrs` (rRNA
#' genes, no codons) are skipped entirely.
#'
#' @param vcfinfo A parsed vcf info data.frame.
#' @param res_region Resistance-region coordinate table.
#' @param h37rv The H37Rv reference genome.
#' @return `vcfinfo` with each multi-codon row replaced by one row per
#'   affected codon; rows not spanning multiple codons are left unchanged.
#'   Rows whose `REF` and `ALT` differ in length (a complex indel block) are
#'   never split - see the comment inside.
#' @noRd
split_consecutives = function(vcfinfo,
                              res_region = empty_region_table,
                              h37rv) {
  # Only blocks with REF and ALT of the same length: splitting cuts both
  # at the same offsets, which has no meaning when an indel makes them
  # differ. A complex block like AGCACGG>CACCT (found in a real sample, embC
  # Ser338fs) used to come out as AG>CA, ACG>CT and G>"" - the last one with an
  # empty ALT, which is not a valid vcf record and corrupted every later read
  # of the local mutation catalog. Such a block is now kept whole.
  ind = which(nchar(vcfinfo$REF) > 1 & nchar(vcfinfo$ALT) > 1 &
                nchar(vcfinfo$REF) == nchar(vcfinfo$ALT))
  if (length(ind) ==0) return(vcfinfo)


  for (i in rev(ind)) {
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
      if (length(j) > 1) {
        jp = lapply(j, function(x) 
          p[p >= res_region$From[x] & p <= res_region$To[x]])
        dupp = unlist(jp)[duplicated(unlist(jp))]
        while (length(dupp) > 0) {
          upstream = grep("upstream", res_region$GeneName[j])
          x = which(sapply(jp, function(x) any(dupp %in% x)))
          if (any(x %in% upstream)) {
            j = j[-max(intersect(x, upstream))]
          } else {
            j = j[-x[length(x)]]
          }
           jp = lapply(j, function(x) 
            p[p >= res_region$From[x] & p <= res_region$To[x]])
          dupp = unlist(jp)[duplicated(unlist(jp))]
        }
      }
      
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

#' Identify start-codon-loss mutations by their HGVS coding notation
#'
#' SnpEff doesn't always flag a mutation at the ATG start codon as
#' `"start_lost"`; this recognizes it directly from the HGVS.c string for
#' the three positions of the start codon (`c.1`, `c.2`, `c.3`), matching
#' any base change that isn't a synonymous substitution at that position.
#'
#' @param HGVS.c Character vector of HGVS coding-sequence change strings
#'   (e.g. `"c.1A>C"`).
#' @return Integer indices of `HGVS.c` entries recognized as start-codon
#'   losses.
#' @noRd
find_start_loss = function(HGVS.c) {
  ind = grep("^c.3G>[ACT]$", HGVS.c)
  ind = union(ind, grep("^c.2T>[ACG]$", HGVS.c))
  ind = union(ind, grep("^c.1[ATG]>C$", HGVS.c))
  return(ind)
}

#' Compute per-record coverage and alternative allele frequency
#'
#' Coverage is reference-allele reads (`RO`) plus alternative-allele reads
#' (`AO`, summed across alleles if a locus has more than one). When `AO` is
#' character (multi-allele loci store it as a comma-separated string),
#' frequency is computed per allele and re-joined into a comma-separated
#' string; for single-allele loci it's a simple ratio.
#'
#' @param vcfinfo A parsed vcf info data.frame with `RO`/`AO` columns.
#' @return `vcfinfo` with `COV` and `FREQ` columns added.
#' @noRd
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

#' Sanity-check coverage/frequency after splitting multi-allele/codon rows
#'
#' After [split_alleles()] and [split_consecutives()] have potentially
#' produced several rows covering overlapping genomic positions, this
#' verifies the invariants that should still hold: every row overlapping a
#' given position must report the same coverage depth, and the frequencies
#' of all *alleles* overlapping a position must not sum to (meaningfully)
#' more than 1. Violations indicate a bug in the splitting logic upstream,
#' so both checks error rather than silently continuing.
#'
#' The frequency sum is taken once per distinct `.allele_group`, not once
#' per row: split_consecutives() can turn one allele's multi-base call
#' into several sibling rows covering different (but, for a wide call,
#' sometimes still mutually overlapping-with-another-allele's-rows)
#' sub-ranges, and every sibling still carries that one allele's full,
#' undivided frequency - summing every row directly, as this used to,
#' counted that one allele's frequency once per sibling instead of once
#' per allele, and falsely flagged a real multi-allele call as
#' inconsistent (confirmed directly against real production data,
#' 2026-10-01: a 2-allele, 14-base call split into same-position sibling
#' rows this way).
#'
#' @param vcfinfo A parsed, corrected vcf info data.frame with `POS`, `REF`,
#'   `COV`, `FREQ`, `.allele_group` columns.
#' @return `NULL`, invisibly (called for its side-effect of erroring on
#'   inconsistency).
#' @noRd
check_cov_freq = function(vcfinfo) {
  pos = lapply(seq_len(nrow(vcfinfo)), function(i)
    vcfinfo$POS[i] + 0:(nchar(vcfinfo$REF[i])-1))
  for (i in seq_len(nrow(vcfinfo))) {
    j = which(sapply(pos, function(x) any(x %in% pos[[i]])))
    if (!all(vcfinfo$COV[i] == vcfinfo$COV[j]))
      stop(paste("Position", paste(pos[[i]], collapse = ","),
                 "appears multiple times with different coverages"))
    groups = unique(vcfinfo$.allele_group[j])
    freq = sum(sapply(groups, function(g)
      as.numeric(vcfinfo$FREQ[vcfinfo$.allele_group == g][1])))
    if (freq - 1 > 0.05)
      stop(paste("The sum of frequencies of all alelles in position",
                 paste(pos[[i]], collapse = ","), "is greater than 1"))
  }
}

