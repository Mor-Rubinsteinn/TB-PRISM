# bam_to_position_table.py
# Converts a BAM file to an MTBseq-compatible Position Table.
# Replaces the MTBseq TBpile (samtools mpileup) + TBlist steps with a single
# pass using pysam — no intermediate mpileup file is written to disk.
#
# Output columns:
#   #Pos  Insindex  RefBase
#   As Cs Gs Ts Ns GAPs          (forward strand, bases with quality >= minphred)
#   as cs gs ts ns gaps          (reverse strand)
#   Aqual_20 Cqual_20 G_qual_20 Tqual_20 Nqual_20 GAPqual_20  (both strands, quality >= 20)

import pysam
import sys

QUAL20 = 20
BASE_IDX = {'A': 0, 'C': 1, 'G': 2, 'T': 3, 'N': 4}
GAP_IDX  = 5

HEADER = (
    "#Pos\tInsindex\tRefBase\t"
    "As\tCs\tGs\tTs\tNs\tGAPs\t"
    "as\tcs\tgs\tts\tns\tgaps\t"
    "Aqual_20\tCqual_20\tG_qual_20\tTqual_20\tNqual_20\tGAPqual_20\n"
)
ZERO_ROW = "\t".join(["0"] * 18)  # 6 fwd + 6 rev + 6 qual20


def row(pos, ref_base, fwd, rev, q20):
    return (
        f"{pos}\t0\t{ref_base}\t"
        + "\t".join(map(str, fwd))
        + "\t"
        + "\t".join(map(str, rev))
        + "\t"
        + "\t".join(map(str, q20))
        + "\n"
    )


def bam_to_position_table(bam_path, ref_path, out_path, minphred=4):
    with pysam.FastaFile(ref_path) as fasta, \
         pysam.AlignmentFile(bam_path, "rb") as bam, \
         open(out_path, "w") as out:

        out.write(HEADER)

        chrom   = fasta.references[0]
        ref_len = fasta.get_reference_length(chrom)
        ref_seq = fasta.fetch(chrom)

        prev_pos = 0  # last 0-based position written + 1

        for col in bam.pileup(
            chrom, 0, ref_len,
            min_base_quality=minphred,
            stepper="all",          # all reads, no extra filters
            ignore_overlaps=False,  # count both reads of a pair at overlaps
            truncate=True,          # stay within [0, ref_len)
        ):
            cur_pos = col.reference_pos  # 0-based

            # Write zero-coverage rows for positions skipped by pileup
            for p in range(prev_pos, cur_pos):
                out.write(f"{p + 1}\t0\t{ref_seq[p].upper()}\t{ZERO_ROW}\n")

            # Tally bases at this position
            fwd = [0] * 6
            rev = [0] * 6
            q20 = [0] * 6

            for pr in col.pileups:
                if pr.is_refskip:
                    continue

                is_rev = pr.alignment.is_reverse

                if pr.is_del:
                    b = GAP_IDX
                    q = 0  # deletions have no base quality
                else:
                    base = pr.alignment.query_sequence[pr.query_position].upper()
                    b    = BASE_IDX.get(base, 4)  # unknown bases → N
                    q    = pr.alignment.query_qualities[pr.query_position]

                if is_rev:
                    rev[b] += 1
                else:
                    fwd[b] += 1

                if q >= QUAL20:
                    q20[b] += 1

            out.write(row(cur_pos + 1, ref_seq[cur_pos].upper(), fwd, rev, q20))
            prev_pos = cur_pos + 1

        # Write zero-coverage rows for any trailing positions
        for p in range(prev_pos, ref_len):
            out.write(f"{p + 1}\t0\t{ref_seq[p].upper()}\t{ZERO_ROW}\n")


bam_to_position_table(
    bam_path  = snakemake.input.bam,
    ref_path  = snakemake.params.ref,
    out_path  = snakemake.output[0],
    minphred  = snakemake.params.minphred,
)
