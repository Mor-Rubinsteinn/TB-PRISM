
io_read_vcf = function(vcffile, verbose= F) {
  vcf = vcfR::read.vcfR(vcffile, verbose = verbose)
  x = vcfR::getFIX(vcf)
  if (is.character(x))
    x = data.frame(t(x))
  if (length(x) ==0 || nrow(x) == 0)
    return(NULL) else 
    return(vcf)
}
