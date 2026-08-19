# call_variants.R
# Converts a Position Table to Called variants and Uncovered files.
# Replaces the MTBseq TBvariants step.
#
# Filters applied to call a SNP:
#   mincovf  — forward reads supporting the alt allele  >= mincovf
#   mincovr  — reverse reads supporting the alt allele  >= mincovr
#   minfreq  — alt allele frequency (0–100)             >= minfreq
#
# A position is uncovered when total coverage (forward + reverse) == 0.
#
# Annotation columns are omitted.

log_file <- file(snakemake@log[[1]], open = "wt")
sink(log_file, type = "message")

library(data.table)

mincovf  <- as.integer(snakemake@params$mincovf)
mincovr  <- as.integer(snakemake@params$mincovr)
minfreq  <- as.numeric(snakemake@params$minfreq)

# ---------------------------------------------------------------------------
# Read position table
# ---------------------------------------------------------------------------
pt <- data.table::fread(snakemake@input[[1]], sep = "\t", header = TRUE)
# fread strips the leading # from the first column name
setnames(pt, 1L, "Pos")

# ---------------------------------------------------------------------------
# Total coverage per strand
# ---------------------------------------------------------------------------
pt[, TotalFwd := As + Cs + Gs + Ts + Ns + GAPs]
pt[, TotalRev := as + cs + gs + ts + ns + gaps]
pt[, TotalCov := TotalFwd + TotalRev]

# ---------------------------------------------------------------------------
# For each position find the best (highest coverage) non-reference allele.
# We only consider A, C, G, T — not N or GAP — as callable SNP alleles.
# ---------------------------------------------------------------------------
bases     <- c("A", "C", "G", "T")
fwd_cols  <- c("As", "Cs", "Gs", "Ts")
rev_cols  <- c("as", "cs", "gs", "ts")
q20_cols  <- c("Aqual_20", "Cqual_20", "G_qual_20", "Tqual_20")

# Matrix of alt-allele forward counts for every base × position
fwd_mat <- as.matrix(pt[, ..fwd_cols])
rev_mat <- as.matrix(pt[, ..rev_cols])
q20_mat <- as.matrix(pt[, ..q20_cols])

# Zero out the reference allele for each position so it is not chosen as alt
ref_idx <- match(toupper(pt$RefBase), bases)
valid   <- !is.na(ref_idx)   # positions where RefBase is A/C/G/T

tot_mat <- fwd_mat + rev_mat
for (i in which(valid)) {
  tot_mat[i, ref_idx[i]] <- 0L
}

# Best alt allele = highest total coverage among non-ref bases
alt_col  <- max.col(tot_mat, ties.method = "first")
alt_base <- bases[alt_col]

pt[, AltAllele := alt_base]
pt[, AltFwd    := fwd_mat[cbind(seq_len(nrow(pt)), alt_col)]]
pt[, AltRev    := rev_mat[cbind(seq_len(nrow(pt)), alt_col)]]
pt[, AltQual20 := q20_mat[cbind(seq_len(nrow(pt)), alt_col)]]
pt[, AltCov    := AltFwd + AltRev]
pt[, Freq      := ifelse(TotalCov > 0, AltCov / TotalCov * 100, 0)]

# ---------------------------------------------------------------------------
# Apply variant filters
# ---------------------------------------------------------------------------
is_variant <- valid &
  pt$AltFwd  >= mincovf &
  pt$AltRev  >= mincovr &
  pt$Freq    >= minfreq

is_uncovered <- pt$TotalCov == 0L

# ---------------------------------------------------------------------------
# Build output data.frames
# ---------------------------------------------------------------------------

variants <- data.frame(
  `#Pos`              = pt$Pos[is_variant],
  Insindex            = 0L,
  Ref                 = pt$RefBase[is_variant],
  Type                = "SNP",
  Allel               = pt$AltAllele[is_variant],
  CovFor              = pt$AltFwd[is_variant],
  CovRev              = pt$AltRev[is_variant],
  Qual20              = pt$AltQual20[is_variant],
  Freq                = sprintf("%.2f", pt$Freq[is_variant]),
  Cov                 = pt$AltCov[is_variant],
  check.names         = FALSE
)

uncovered <- data.frame(
  `#Pos`              = pt$Pos[is_uncovered],
  Insindex            = 0L,
  Ref                 = pt$RefBase[is_uncovered],
  Type                = "Unc",
  Allel               = "U",
  CovFor              = 0L,
  CovRev              = 0L,
  Qual20              = 0L,
  Freq                = "0",
  Cov                 = 0L,
  check.names         = FALSE
)

# ---------------------------------------------------------------------------
# Write output
# ---------------------------------------------------------------------------
write.table(variants,  snakemake@output$variants,
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(uncovered, snakemake@output$uncovered,
            sep = "\t", quote = FALSE, row.names = FALSE)

message(sprintf("Variants called:   %d", nrow(variants)))
message(sprintf("Uncovered positions: %d", nrow(uncovered)))

sink(type = "message")
close(log_file)
