io_write_vcf = function(vcfmeta, vcffix, vcffile) {
  # Writing to a temp file and renaming over the target so a process killed
  # mid-write never leaves a truncated/corrupted vcf at `vcffile`.
  tmpfile = tempfile(pattern = paste0(".", basename(vcffile), "."),
                     tmpdir = dirname(vcffile))
  write.table(x = data.frame(meta = vcfmeta), file = tmpfile,
              append = F, quote = F, sep = "\t", row.names = F, col.names = F)
  write(x = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        file = tmpfile, append = T)
  vlines = vcffix[, 1]
  for (i in 2:ncol(vcffix))
    vlines = paste(vlines, vcffix[[i]], sep = "\t")
  write(x = vlines, file = tmpfile, ncolumns = 1, append = T, sep = "\n")
  file.rename(tmpfile, vcffile)
  invisible()
}
