# Getting a sample name, a list of mutation IDs found in this sample, and a 
# data.frame with all previous samples and all mutations found in each sample.
# Checking if the new sample name appears in the table. If so, checking if all 
# its mutations appear in the table as present in this sample. if no - giving a 
# warning. 
# Returning a list containing a data.frame with this sample name and all its 
# mutations to add to the global data.frame. If all its mutations are already
# recorded in the global data.frame, so there is no new information, returning 
# an empty data.frame.
# If a sample has no mutation, it will be recorded as if it has a mutation and 
# the ID of this mutation is 0.
# If this sample already appears in the global table, but with different mutations,
# returning a list with one data.frame of the previously recorded mutations 
# for this sample, and one data.frame with new mutations found in this sample.

compare_sample_mut_to_all = function(samplename, mutation_id, all_sample_mut) {
  
  # A table with sample name and mutation id
  # We want to keep a record that no mutation was found in this sample.
  if (length(mutation_id) == 0) {
    new_sample_mut = data.frame(samplename = samplename, mutation_id = 0)    
  } else {
    new_sample_mut = data.frame(samplename = samplename, 
                                mutation_id = mutation_id)
  }
  
  old_sample_mut = all_sample_mut[all_sample_mut$samplename == samplename, ]
    
  if (samplename %in% all_sample_mut$samplename) {
    old_mutation_id = old_sample_mut$mutation_id
    
    # If the mutations found previously are different that the current ones
    if (!setequal(mutation_id, old_mutation_id)) {
      msg = paste("Sample", samplename, "has been analyzed before and the", 
                  "resistance mutations found were different.")
      logger::log_warn(msg)
    } else {
      msg = paste("Sample", samplename, "has been analyzed before and the", 
                  "resistance mutations found were identical.")
      logger::log_info(msg)
      new_sample_mut = new_sample_mut[0, ]
    }
  }
  return(list(old_mut = old_sample_mut, new_mut = new_sample_mut))
}
