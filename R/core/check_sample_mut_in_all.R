# Getting a sample name, a list of mutation IDs found in this sample, and a 
# data.frame with all previous samples and all mutations found in each sample.
# Checking if the new sample name appears in the table. If so, checking if all 
# its mutations appear in the table as present in this sample. if no- throwing 
# an error. If this sample name does not appear in the table, returning a data.frame
# with this sample name and all its mutations to add to the global data.frame.
# If a sample has no mutation, it will be recorded as if it has a mutation and 
# the ID of this mutation is 0.

check_sample_mut_in_all = function(samplename, mutation_id, all_sample_mut) {
  
  # We want to keep a record that no mutation was found in this sample.
  if (length(mutation_id) ==0)
    return(data.frame(samplename = samplename, mutation_id = 0))
  
  # A table with sample name and mutation id
  sample_mut = data.frame(samplename = samplename, 
                          mutation_id = mutation_id)

  if (samplename %in% all_sample_mut$samplename) {
    # mutation_id = sample_mut$mutation_id[sample_mut$samplename == samplename]
    old_mutation_id = all_sample_mut$mutation_id[all_sample_mut$samplename == samplename]
    # If the mutations found previously are different that the current ones
    if (!setequal(mutation_id, old_mutation_id)) {
      msg = paste("Sample", samplename, "has been analyzed before and the", 
                  "resistance mutations found were different.")
      stop(msg)
    } else
      sample_mut = sample_mut[0, ]
  }
  return(sample_mut)
}




  
