io_read_resistance = function(filename, druglist) {
  colClasses = rep("character", 12)
  colClasses[c(1, 7:8)] = "numeric"
  restext = scan(filename, what = "", sep = "\n", quiet = T, blank.lines.skip = F)
  restext = gsub("\t+$", "", restext)
  blankline = which(restext == "")
  if (length(blankline) == 0) 
    blankline = sapply(names(druglist), function(d) 
      which(restext==d || restext == druglist[[d]]))
  resistance = lapply(names(druglist), function(drug) {
    drugline = which(restext == drug | restext == druglist[[drug]])
    if (length(drugline) ==0) {
      # cat(drug, "")
      a = lapply(restext, function(x) 
        c(
          grep(x, drug, ignore.case = T), 
          grep(x, druglist[[drug]], ignore.case = T)
          ))
      drugline = which(sapply(a, length) == 1 & restext != "")
    }
    if (length(drugline) == 0) 
      return(list(mutations = NULL, 
                  summary = "No Data"))
    
    drugsummary = restext[drugline +1]
    endline = min(blankline[blankline >drugline]-1, length(restext))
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
