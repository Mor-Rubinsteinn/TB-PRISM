#!/usr/bin/env python3
"""Regenerate demo_data/DEMO001_L1_R{1,2}.fq.gz - a tiny, synthetic paired-end
read set for validating a TB-PRISM install's resistance-calling toolchain
(bwa/samtools/freebayes/bcftools/snpeff/snakemake), without needing real WGS
data, a Kraken2 database, or MTBseq.

Simulates ~40x coverage over an 8kb window of the bundled H37Rv reference
around rpoB (chr:758000-766000, comfortably covering the gene plus flanking
region), with one deliberately injected mutation: rpoB p.Ser450Leu
(NC_000962.3:761154 TCG>CTT), the WHO catalogue's grade-1 ("Assoc w R")
rifampicin-resistance variant (WHO_catalogue_2nd_edition.tab, variant
"rpoB_p.Ser450Leu"). No other mutations are introduced (wgsim -r 0) so the
expected result is fully deterministic: exactly one variant, at exactly that
position, that should be detected as conferring rifampicin resistance.

Requires wgsim (ships with samtools/htslib) and gzip on PATH. Run from the
repo root:

    python3 scripts/generate_demo_data.py

See README.md's Quickstart section for how to use the generated files.
"""
import gzip
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
REF_FASTA = REPO_ROOT / "reference_data" / "M._tuberculosis_H37Rv_2015-11-13.fasta"
OUT_DIR = REPO_ROOT / "demo_data"

# rpoB p.Ser450Leu: NC_000962.3:761154, REF TCG -> ALT CTT (1-based).
MUT_POS = 761154
MUT_REF = "TCG"
MUT_ALT = "CTT"
WINDOW_START, WINDOW_END = 758000, 766000  # 1-based, inclusive


def read_fasta(path):
    header, seq_lines = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                header = line.strip()
            else:
                seq_lines.append(line.strip())
    return header, "".join(seq_lines)


def write_fasta(path, header, seq, width=70):
    with open(path, "w") as f:
        f.write(header + "\n")
        for i in range(0, len(seq), width):
            f.write(seq[i:i + width] + "\n")


def main():
    if shutil.which("wgsim") is None:
        sys.exit("wgsim not found on PATH (ships with samtools/htslib)")

    _, genome = read_fasta(REF_FASTA)
    zero_based = MUT_POS - 1
    actual_ref = genome[zero_based:zero_based + len(MUT_REF)]
    if actual_ref.upper() != MUT_REF:
        sys.exit(f"Reference mismatch at {MUT_POS}: expected {MUT_REF}, found {actual_ref}")

    window = genome[WINDOW_START - 1:WINDOW_END]
    mut_offset = zero_based - (WINDOW_START - 1)
    mutated_window = window[:mut_offset] + MUT_ALT + window[mut_offset + len(MUT_REF):]

    OUT_DIR.mkdir(exist_ok=True)
    tmp_fasta = OUT_DIR / "_tmp_rpob_window_mutated.fasta"
    write_fasta(tmp_fasta, ">rpoB_window_S450L_mutated", mutated_window)

    tmp_r1, tmp_r2 = OUT_DIR / "_tmp_R1.fq", OUT_DIR / "_tmp_R2.fq"
    # -N 1100: ~40x coverage of the 8001bp window at 150bp paired-end reads.
    # -r 0: no additional random mutations - the injected one above is the
    # only variant this dataset should ever produce.
    # -e 0.005: a modest, realistic sequencing error rate.
    # -S 42: fixed seed, so this script is reproducible.
    subprocess.run(
        ["wgsim", "-N", "1100", "-1", "150", "-2", "150", "-r", "0",
         "-e", "0.005", "-S", "42", str(tmp_fasta), str(tmp_r1), str(tmp_r2)],
        check=True)

    for tmp, final in [(tmp_r1, "DEMO001_L1_R1.fq.gz"), (tmp_r2, "DEMO001_L1_R2.fq.gz")]:
        with open(tmp, "rb") as src, gzip.open(OUT_DIR / final, "wb") as dst:
            shutil.copyfileobj(src, dst)

    for tmp in [tmp_fasta, tmp_r1, tmp_r2]:
        tmp.unlink()

    print(f"Wrote {OUT_DIR / 'DEMO001_L1_R1.fq.gz'} and {OUT_DIR / 'DEMO001_L1_R2.fq.gz'}")


if __name__ == "__main__":
    main()
