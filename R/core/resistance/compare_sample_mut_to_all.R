#' Reconcile one sample's found mutations against the cross-run mutation log
#'
#' `all_sample_mut` is a shared, ever-growing table (one row per
#' sample/mutation-ID pair) recording which catalog mutations were found in
#' every sample ever processed. This checks whether `samplename` already has
#' an entry there and, if so, whether its mutation set matches what was just
#' found again (logging a warning if not - e.g. the catalog or variant
#' calling changed between runs).
#'
#' If a sample has no mutations at all, it is still recorded, using a
#' sentinel mutation ID of `0`, so that "this sample was analyzed and found
#' clean" is distinguishable from "this sample was never analyzed".
#'
#' @param samplename Sample ID.
#' @param mutation_id Integer/character vector of catalog mutation IDs found
#'   in this sample (possibly empty).
#' @param all_sample_mut The shared data.frame of all samples' mutations,
#'   with `samplename` and `mutation_id` columns.
#' @return A list with `old_mut` (this sample's previously-recorded rows in
#'   `all_sample_mut`, if any) and `new_mut` (the rows to append for this
#'   run - empty if the mutation set is unchanged from before, so there is
#'   nothing new to record).
#' @noRd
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
