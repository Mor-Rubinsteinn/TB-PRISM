
# Uniform names
# Make sure we always give the same names to the following columns:
# position, 
# reference allele,
# alternative allele, 
# alternative allele freqency,
# coverage depth
mut_table_uniform_names = function(mut_table) {
  # Names that must appear in the table
  uninames = data.frame(uniname = c("POS", "REF", "ALT"), 
                        pattern = c("pos", "ref", "alt"))
  for (i in seq_len(nrow(uninames))) {
     mut_table = change_table_name(mut_table, 
                              uniname = uninames$uniname[i], 
                              namepattern = uninames$pattern[i], 
                              must = TRUE)
  } 
  
  # Names that are optional, but cannot appear more than once
  op_uninames = data.frame(uniname = c("FREQ", "COV"), 
                           pattern = c("fre?q", "cov"))
  for (i in seq_len(nrow(op_uninames))) {
    mut_table = change_table_name(mut_table, 
                             uniname = op_uninames$uniname[i], 
                             namepattern = op_uninames$pattern[i], 
                             must = FALSE)
  }
  return(mut_table)
}

# Change a name of a column in a data.frame:
# df - A data.frame
# namepattern - A variable with a string matching the relevant column name. 
# uniname - the name to give the column. 
# must - a boolean. If TRUE a column with this name must appear.
change_table_name = function(df, uniname, namepattern, must = TRUE) {
  x = grep(paste0("^ *#*", namepattern) , names(df), ignore.case = T)
  if (length(x) > 1) {
    x1 = grep(paste0("^", namepattern, "$"), names(df), ignore.case = T)
    if (length(x1) == 1) x = x1
  }
  if (length(x) > 1)
    stop(paste(c(
      paste0("Found several column names matching \'", uniname, "\':", 
             names(df)[x]), collapse = "\n")))
  
  if (must & length(x) ==0)
    stop(paste0("Found no column names matching \'", uniname, "\'."))
  if (length(x) == 1) {
    names(df)[x] <- uniname
  }
  return(df)
}

# Each mutation has a 'signature' made of it's genomic position, 
# the reference allel and the variant allele
get_mutation_signature = function(mut_table) {
  mut_table = mut_table_uniform_names(mut_table)
  paste(mut_table[, "POS"], mut_table[, "REF"], mut_table[, "ALT"])
}

# Take a mutation spreading over several nucleotides and remove unneccessary nuclotides
# (Remove identical nucleotides form the ends, except for the first nucleotide in indels).
simplify_mutation = function(mut_table) {
  mut_table = mut_table_uniform_names(mut_table)
  if (class(mut_table) != "data.frame" || !all(c("POS", "REF", "ALT") %in% names(mut_table))) stop()
  if (nrow(mut_table) > 1) stop()
  if (nrow(mut_table) ==0) return(mut_table)
  alt = mut_table$ALT
  ref = mut_table$REF
  pos = as.numeric(mut_table$POS)
  if (nchar(ref) == nchar(alt)) {
    different = which(strsplit(alt, split = '')[[1]] != strsplit(ref, split = '')[[1]])
    x = substring(alt, min(different), max(different))
    pos = pos + min(different) -1
    ref = substring(ref, min(different), max(different))
    alt = substring(alt, min(different), max(different))
    if ("TYPE" %in% names(mut_table)) mut_table$TYPE = "snp"
    if ("CIGAR" %in% names(mut_table)) {
      x =rep("M", nchar(ref))
      x[strsplit(alt, split = "")[[1]] != strsplit(ref, split= "")[[1]]] = "X"
      if (length(x) == 1) cigar = paste("1", x, sep= "") else {
        d = which(x[seq_len(length(x)-1)] != x[2:length(x)])
        d = c(d, length(x))
        cigar = lapply(d, function(i) {
          if (i == d[1]) return(x[seq_len(i)]) else return(x[(d[which(d==i)-1]+1):i])
        })
        cigar = sapply(cigar, function(x) paste(length(x), x[1], sep = ""))
        cigar = paste(cigar, collapse = "")
      }
      mut_table$CIGAR = cigar
    }
  } else {
    if (nchar(ref) > nchar(alt)) { # deletions:
      # Removing unwanted bases from the head of the alleles
      while (nchar(alt) > 1 && substring(ref, 1, 2) == substring(alt, 1, 2)) {
        alt = substring(alt, 2, nchar(alt))
        ref = substring(ref, 2, nchar(ref))
        pos = pos+1
      }
      # Removing unwanted bases from the tail of the alleles
      while (nchar(alt) > 1 && substring(ref, nchar(ref), nchar(ref)) ==
             substring(alt, nchar(alt), nchar(alt))) {
        alt = substring(alt, 1, nchar(alt)-1)
        ref = substring(ref, 1, nchar(ref)-1)
      }
      if (nchar(alt) == 1) {
        if ("TYPE" %in% names(mut_table))
          mut_table$TYPE = "del"
      }
    } else { #insertions
      # Removing unwanted bases from the head of the alleles
      while (nchar(ref) > 1 && substring(ref, 1, 2) == substring(alt, 1, 2)) {
        alt = substring(alt, 2, nchar(alt))
        ref = substring(ref, 2, nchar(ref))
        pos = pos+1
      }
      # Removing unwanted bases from the tail of the alleles
      while (nchar(ref) > 1 && substring(ref, nchar(ref), nchar(ref)) ==
             substring(alt, nchar(alt), nchar(alt))) {
        alt = substring(alt, 1, nchar(alt)-1)
        ref = substring(ref, 1, nchar(ref)-1)
      }
      if ("TYPE" %in% names(mut_table))
        if (nchar(ref) == 1) mut_table$TYPE = "ins" else mut_table$TYPE = "complex"
    }
    if ("CIGAR" %in% names(mut_table))
      mut_table$CIGAR = gsub("^[0-9]+M", "", gsub("[0-9]+M$", "", mut_table$CIGAR))
  }
  mut_table$POS = pos
  mut_table$REF = ref
  mut_table$ALT = alt
  return(mut_table)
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


# Adding the new mutations found to a vcf file with all the mutations found by us.
# Giving an ID to the new mutations
# The mutations cannot be just written to the end of the file, because they have 
# to be sorted by genome position.
update_mut_table = function(newm_table, oldm_table) {
  newm_table = mut_table_uniform_names(newm_table)
  oldm_table = mut_table_uniform_names(oldm_table)
  
  oldm_table$POS = as.integer(oldm_table$POS)
  oldvar = gsub("graded_variant=", "", oldm_table$INFO)
  oldvar = gsub(";.*", "", oldvar)
  old_signature = get_mutation_signature(oldm_table)
  new_signature = get_mutation_signature(newm_table)
  inold = new_signature %in% old_signature
  # Checking that all mutations that are already in the old mutation table 
  # have the same variant annotation in the new mutation table as before
  if (sum(inold) >0) {
    inoldind = which(inold)
    ind = sapply(inoldind, function(i) which(old_signature == new_signature[i]))
    if (!all(newm_table$variant[inoldind] == oldvar[ind])) {
      nv = newm_table$variant[inoldind][newm_table$variant[inoldind] != oldvar[ind]]
      ov = oldvar[ind][newm_table$variant[inoldind] != oldvar[ind]]
      nm = new_signature[inold][newm_table$variant[inoldind] != oldvar[ind]]
      stop(msg = paste(paste("Variants in old vcf file are not the same as new", 
      "variants for the following mutations:"), 
      paste0("Mutation: ", nm, "; Existing variant: ", ov, "; New variant: ", nv), 
      sep = "\n"))
    }
  }
  
  if (all(inold)) return(oldm_table)
  newm_table = newm_table[!inold, ]

  # Giving IDs to the new mutations:
  newid = new_mutations_id(newm_table, oldm_table$ID)
  n = nrow(newm_table)
  x = data.frame(CHROM = newm_table$chromosome, 
                 POS = newm_table$POS, 
                 ID = newid, 
                 REF = newm_table$REF, 
                 ALT = newm_table$ALT, 
                 QUAL = rep(100, n), 
                 FILTER = rep("PASS", n))
  
  x$INFO = new_mutations_info(newm_table$variant, newid)
  oldnewm_table = rbind(oldm_table, x)
  oldnewm_table = oldnewm_table[order(oldnewm_table$CHROM, 
                                      as.numeric(oldnewm_table$POS)), ]
  return(oldnewm_table)
}  
  
# Giving IDs to the new mutations:
new_mutations_id = function(newm_table, oldID) {
  n = nrow(newm_table)
  maxid = max(c(0, as.numeric(gsub(".*_", "", oldID))))
  return(paste("OUR", maxid + (seq_len(n)), sep = "_"))
}

new_mutations_info = function(variant, mutid) {
  paste0("graded_variant=", variant, ";ID=", mutid)
}

# According to the WHO catalog of mutations from 2023, Change in nucleotide
# 761152 (nucleotide 1346 of rpoB) from T to A (rpoB Leu449Gln), if present in 
# minority of the reads, might be an artefact of the Illumina technology, 
# and should not be called resistant.
ignore_761152 = function(mut_table) {
  mut_table = mut_table_uniform_names(mut_table)
  x = mut_table$POS == 761152
  x = x & mut_table$REF == "T"
  x = x & mut_table$ALT == "A"
  x = x & mut_table$FREQ < 0.5
  return(mut_table[!x, ])  
}

# A 62 bases deletion sometimes appear inside a repeat region near the 3' end of 
# fbiC. 
# This mutation is real. In fact, as I observed, in isolates that have 
# the mutation it is present in only part of the reads, but the reads that 'lack' 
# this deletion do not cover the whole repeat region. Therefore the existence of 
# reads without the deletion is the artifact. Nevertheless, this mutation is not 
# Predicted to affect the gene sequence, so it is ignored.
correct_fbiC_Ala855fs_freq = function(mut_table, freq_cutoff = 0.05) {
  mut_table = mut_table_uniform_names(mut_table)
  x = mut_table$POS == 1305494 & nchar(mut_table$REF) == 63 & mut_table$ALT == "C"
  if (sum(x) >0)
    if (mut_table$FREQ[x] > freq_cutoff) {
      mut_table$COV[x] = mut_table$COV[x] * as.numeric(mut_table$FREQ[x])
      mut_table$FREQ[x] = 1
    }
  return(mut_table)
}


# Adding new mutations an 'old' table of mutations.
# The mutations cannot be just written to the end of the file, because they have 
# to be sorted by genome position.
add_2_mut_table = function(newm_table, oldm_table) {
  newm_table = unif
  oldm_table$POS = as.integer(oldm_table$POS)
  oldvar = gsub("graded_variant=", "", oldm_table$INFO)
  oldvar = gsub(";.*", "", oldvar)
  old_signature = get_mutation_signature(oldm_table)
  new_signature = get_mutation_signature(newm_table)
  inold = new_signature %in% old_signature
  # Checking that all mutations that are already in the old mutation table 
  # have the same variant annotation in the new mutation table as before
  if (any(inold)) {
    inoldind = which(inold)
    ind = sapply(inoldind, function(i) which(old_signature == new_signature[i]))
    if (!all(newm_table$variant[inoldind] == oldvar[ind])) {
      nv = newm_table$variant[inoldind][newm_table$variant[inoldind] != oldvar[ind]]
      ov = oldvar[ind][newm_table$variant[inoldind] != oldvar[ind]]
      nm = new_signature[inold][newm_table$variant[inoldind] != oldvar[ind]]
      stop(msg = paste(paste("Variants in old vcf file are not the same as new", 
                             "variants for the following mutations:"), 
                       paste0("Mutation: ", nm, "; Existing variant: ", ov, "; New variant: ", nv), 
                       sep = "\n"))
    }
  }
  
  if (all(inold)) return(oldm_table)
  newm_table = newm_table[!inold, ]
  n = nrow(newm_table)
  maxid = max(c(0, as.numeric(gsub(".*ID=OUR_", "", oldm_table$INFO))))
  newid = paste("ID=OUR", maxid + seq_len(n), sep = "_")
  if (any(newid %in% gsub(".*ID=","", oldm_table$INFO))) stop()
  info = paste("graded_variant", newm_table$variant, sep = "=")
  info = paste(info, newid, sep = ";")
  x = data.frame(CHROM = newm_table$chromosome, POS = newm_table$POS, 
                 ID = rep(NA, n), REF = newm_table$REF, 
                 ALT = newm_table$ALT, QUAL = rep(100, n), 
                 FILTER = rep("PASS", n), INFO=info)
  oldnewm_table = rbind(oldm_table, x)
  oldnewm_table = oldnewm_table[order(oldnewm_table$CHROM, 
                                      as.numeric(oldnewm_table$POS)), ]
  return(oldnewm_table)
}  

