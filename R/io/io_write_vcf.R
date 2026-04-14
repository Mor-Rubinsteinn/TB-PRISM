io_write_vcf = function(vcfmeta, vcffix, vcffile) {
  write.table(x = data.frame(meta = vcfmeta), file = vcffile, 
              append = F, quote = F, sep = "\t", row.names = F, col.names = F)
  write(x = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", 
        file = vcffile, append = T)
  vlines = vcffix[, 1]
  for (i in 2:ncol(vcffix))
    vlines = paste(vlines, vcffix[[i]], sep = "\t")
  write(x = vlines, file = vcffile, ncolumns = 1, append = T, sep = "\n")
  invisible()
}
