
#' Standardize the column names of a mutation table
#'
#' Mutation tables come from several sources (MTBseq output, catalog files,
#' vcf-derived tables) with inconsistent column naming/casing. This renames
#' whichever columns match a set of known patterns to a single canonical
#' name, so that every downstream function in this package can rely on
#' `POS`/`REF`/`ALT` (required) and `FREQ`/`COV`/`Gene` (optional) existing
#' with those exact names. See [change_table_name()] for the matching and
#' de-duplication rules applied per column.
#'
#' @param mut_table A mutation table (data.frame).
#' @return `mut_table` with its position/allele/coverage/gene columns
#'   renamed to the canonical `POS`, `REF`, `ALT`, `FREQ`, `COV`, `Gene`.
#' @noRd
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
  op_uninames = data.frame(uniname = c("FREQ", "COV", "Gene"),
                           pattern = c("fre?q", "cov", "gene"))
  for (i in seq_len(nrow(op_uninames))) {
    mut_table = change_table_name(mut_table,
                             uniname = op_uninames$uniname[i],
                             namepattern = op_uninames$pattern[i],
                             must = FALSE)
  }
  return(mut_table)
}

#' Rename the column of a data.frame matching a name pattern
#'
#' Matches column names case-insensitively against `^ *#*<namepattern>`
#' (allowing for a leading `#` or spaces, as seen e.g. in vcf header-derived
#' column names). If more than one column matches loosely, narrows to an
#' exact match on `namepattern`. If several columns still match by exact
#' name, that's tolerated only when they hold identical values (redundant
#' duplicate columns, which are collapsed to one) - a mismatch is an error,
#' since it means the source data is ambiguous about what this column
#' should be.
#'
#' @param mut_table A data.frame.
#' @param uniname The canonical name to give the matched column.
#' @param namepattern Regex fragment (case-insensitive) identifying the
#'   column, e.g. `"pos"`.
#' @param must If `TRUE` (default), error when no column matches; if
#'   `FALSE`, silently leave `mut_table` unchanged when nothing matches.
#' @return `mut_table` with the matched column (if any) renamed to
#'   `uniname`, and any redundant duplicate columns removed.
#' @noRd
change_table_name = function(mut_table, uniname, namepattern, must = TRUE) {
  x = grep(paste0("^ *#*", namepattern) , names(mut_table), ignore.case = T)
  if (length(x) > 1) {
    x = grep(paste0("^", namepattern, "$"), names(mut_table), ignore.case = T)
  }
  if (length(x) > 1) {
    # There maybe several columns with the same name and the same value. In 
    # such a case we just remove the redudant columns and leave only one. If
    # several columns have the same name but DIFFERENT VALUES it's an error.
    for (j in x[-1]) {
      if (!all(mut_table[[j]] == mut_table[[x[1]]])) {
        stop(paste(c(
          paste0("Found several column names matching \'", uniname, "\':"),
          names(mut_table)[x], 
          "with differernt values"), collapse = "\n"))
      }
    }
    mut_table = mut_table[-x[-1]]
  }

  if (must & length(x) ==0)
    stop(paste0("Found no column names matching \'", uniname, "\'."))
  if (length(x) == 1) {
    names(mut_table)[x] <- uniname
  }
  return(mut_table)
}

#' Build a per-row mutation "signature" string (position + ref + alt)
#'
#' Used throughout this package as a fast, order-independent identifier for
#' matching mutations across different tables (e.g. a sample's vcf rows
#' against catalog rows), since a mutation's genomic position and alleles
#' uniquely identify it regardless of which table it came from.
#' `mut_table` is run through [mut_table_uniform_names()] first so this
#' works regardless of the input table's original column naming.
#'
#' @param mut_table A mutation table (data.frame).
#' @return A character vector, one signature string (`"POS REF ALT"`) per
#'   row of `mut_table`.
#' @noRd
get_mutation_signature = function(mut_table) {
  mut_table = mut_table_uniform_names(mut_table)
  paste(mut_table[, "POS"], mut_table[, "REF"], mut_table[, "ALT"])
}

#' Trim a single mutation's ref/alt alleles down to their minimal form
#'
#' Some variant callers report more nucleotides than strictly changed (e.g.
#' padding an indel with unchanged flanking bases, or reporting a
#' multi-nucleotide substitution where only some positions actually
#' differ). This strips identical leading/trailing bases from `REF`/`ALT`
#' (keeping the anchor base required for indel notation), adjusts `POS`
#' accordingly, and updates `TYPE`/`CIGAR` columns if present to match the
#' now-minimal representation. Operates on exactly one row.
#'
#' @param mut_table A one-row mutation table (already run through
#'   [mut_table_uniform_names()], or with `POS`/`REF`/`ALT` present) - the
#'   function errors if given more than one row, and returns a zero-row
#'   table unchanged.
#' @return `mut_table` with `POS`, `REF`, `ALT` (and `TYPE`/`CIGAR` if
#'   present) reduced to their minimal, non-redundant form.
#' @noRd
simplify_mutation = function(mut_table) {
  mut_table = mut_table_uniform_names(mut_table)
  if (!inherits(mut_table, "data.frame") || !all(c("POS", "REF", "ALT") %in% names(mut_table))) stop()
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

#' Apply a single-variant substitution to a gene sequence
#'
#' Splices `alt` into `geneseq` at `pos`, replacing the `nchar(ref)` bases
#' that `ref` is expected to cover. Used to build the mutated protein
#' sequence needed to determine a variant's amino-acid effect.
#'
#' @param geneseq A `Biostrings::DNAString`/`DNAStringSet` element holding
#'   the gene's (forward-strand, gene-relative) sequence.
#' @param pos 1-based position within `geneseq` where the reference allele
#'   starts.
#' @param ref Reference allele expected at `pos`.
#' @param alt Alternative allele to substitute in.
#' @return A new `Biostrings::DNAString` with the substitution applied.
#' @noRd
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


#' Merge newly-found mutations into the local mutations vcf table
#'
#' For mutations in `newm_table` whose signature already exists in
#' `oldm_table`, verifies the recorded `variant` annotation hasn't changed
#' (a mismatch is treated as an error - it would mean the catalog is
#' internally inconsistent about what a known mutation does) and otherwise
#' drops them, since they carry no new information. Genuinely new mutations
#' are assigned fresh `OUR_<n>` IDs (see [new_mutations_id()]) and appended,
#' with the combined table re-sorted by chromosome and position (mutations
#' can't simply be appended at the end of the vcf file - vcf rows must stay
#' position-sorted).
#'
#' @param newm_table Newly-found mutations (with `chromosome`, `POS`, `REF`,
#'   `ALT`, `variant` columns).
#' @param oldm_table The existing local mutations vcf table, as a
#'   data.frame with vcf-fixed columns (`CHROM`, `POS`, `ID`, `REF`, `ALT`,
#'   `QUAL`, `FILTER`, `INFO`).
#' @return The updated, position-sorted `oldm_table` with any genuinely new
#'   mutations appended and assigned new IDs.
#' @noRd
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

#' Generate fresh `OUR_<n>` IDs for newly-catalogued mutations
#'
#' IDs continue from the highest numeric suffix already used in `oldID`
#' (regardless of prefix), so IDs stay unique and increasing even as the
#' local catalog grows across many pipeline runs.
#'
#' @param newm_table The new mutations needing IDs (only `nrow()` is used).
#' @param oldID Character vector of existing mutation IDs (e.g.
#'   `"OUR_12"`).
#' @return A character vector of new IDs, `"OUR_<n+1>"`, `"OUR_<n+2>"`, ...
#' @noRd
new_mutations_id = function(newm_table, oldID) {
  n = nrow(newm_table)
  maxid = max(c(0, as.numeric(gsub(".*_", "", oldID))))
  return(paste("OUR", maxid + (seq_len(n)), sep = "_"))
}

#' Build the vcf `INFO` field for a newly-catalogued mutation
#'
#' @param variant The variant string (e.g. `"rpoB_p.Ser441Leu"`).
#' @param mutid The mutation's catalog ID (e.g. `"OUR_13"`).
#' @return A character vector of `INFO` strings, `"graded_variant=<variant>;ID=<mutid>"`.
#' @noRd
new_mutations_info = function(variant, mutid) {
  paste0("graded_variant=", variant, ";ID=", mutid)
}

#' Drop low-frequency rpoB 761152 T>A calls (a known Illumina artefact)
#'
#' According to the WHO catalog of mutations from 2023, a change at
#' nucleotide 761152 (nucleotide 1346 of rpoB) from T to A (rpoB Leu449Gln),
#' when present in only a minority of reads, is likely an Illumina
#' sequencing artefact rather than a real minority variant, and should not
#' be called.
#'
#' @param mut_table A mutation table.
#' @param freq_cutoff Allele-frequency threshold below which the call is
#'   dropped (default `0.3`).
#' @return `mut_table` with matching low-frequency rows removed.
#' @noRd
ignore_761152 = function(mut_table, freq_cutoff = 0.3) {
  mut_table = mut_table_uniform_names(mut_table)
  x = mut_table$POS == 761152
  x = x & mut_table$REF == "T"
  x = x & mut_table$ALT == "A"
  x = x & mut_table$FREQ < freq_cutoff
  return(mut_table[!x, ])
}

#' Correct the reported frequency of the fbiC Ala855fs deletion
#'
#' A 62-base deletion sometimes appears inside a repeat region near the 3'
#' end of fbiC. The deletion itself is real, but reads that appear to
#' "lack" it are usually reads that simply don't cover the whole repeat
#' region, not reads genuinely showing the reference allele - i.e. the
#' *absence* of the deletion in some reads is the artefact, not its
#' presence. When the reported frequency is above `freq_cutoff` (meaning
#' most reads do show the deletion), this treats it as effectively fixed:
#' coverage is recomputed as `COV * FREQ` and frequency is set to `1`.
#'
#' @param mut_table A mutation table.
#' @param freq_cutoff Frequency threshold above which the correction is
#'   applied (default `0.05`).
#' @return `mut_table` with `COV`/`FREQ` corrected for the matching row, if
#'   present and above the cutoff.
#' @noRd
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


