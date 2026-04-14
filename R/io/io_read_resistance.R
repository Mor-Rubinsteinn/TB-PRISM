io_read_resistance = function(filename, druglist) {
  colClasses = rep("character", 12)
  colClasses[c(1, 7:8)] = "numeric"
  x = scan(filename, what = "", sep = "\n", quiet = T, blank.lines.skip = F)
  x = gsub("\t+$", "", x)
  blankline = which(x == "")
  if (length(blankline) == 0) 
    blankline = sapply(names(druglist), function(d) 
      which(x==d || x == druglist[[d]]))
  resistance = lapply(names(druglist), function(drug) {
    # cat(drug, "")
    drugline = which(x == drug | x == druglist[[drug]])
    drugsummary = x[drugline +1]
    endline = min(blankline[blankline >drugline]-1, length(x))
    if (endline < drugline + 3) drugmut = NULL else {
      # drugmut = io_read_table(file = filename, colClasses = colClasses, 
                              # skip = drugline+1, nrows = endline-drugline-2)
      drugmut = io_read_table(file = filename, 
                              skip = drugline+1, 
                              nrows = endline-drugline-2)
    }
    return(list(mutations = drugmut, summary = drugsummary))
  })
  names(resistance) = druglist
  return(resistance)
}