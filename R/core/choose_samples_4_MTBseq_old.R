# Input:
#   1. sampleid: A table with IDs of samples
#   2 pipeline_root: were this pipeline is installed
#   3. multiqc: a table summarizing FastQC results
#   4. kraken: a table summarizing kraken2 results
#   
#   5. cutoffs:
#     5a. min_nbase: minimum total number of bases for a sample
#     5b. min_gc: minimum GC content
#     5c. max_gc: maximum GC content
#     5d. Mycobacterium_cutoff: Minimal percentage of reads annotated as genus=Mycobacterium
#     5e. MTBC_cutoff: Minimal percentage of reads annotated as species-complex=Mycobacterium tuberculosis complex
#     5.f Mtb_cutoff: Minimal percentage of reads annotated as species=Mycobacterium tuberculosis

#   
# Returning a table with the following columns:
#   ID: sample ID
#   good: a logical vector specifying which samples meet criteria
#   details: For samples which are not 'good' specifying why they failed.

choose_samples_4_MTBseq = function(sampleid, pipeline_root, kraken, min_nbase, 
                                   min_gc, max_gc, Mycobacterium_cutoff, 
                                   MTBC_cutoff, Mtb_cutoff, multiqc) {

  source(file.path(pipeline_root, "R", "core", "helper_functions", "mtbseq_helpers.R"))
  # Which samples meet the cutoffs and are recommended for taking
  # Starting with all samples:
  takeall = sapply(sampleid$ID, function(id) "")
  good = sapply(sampleid$ID, function(id) TRUE)
  
  # Making sure the number of sequences is enough
  # Filtering samples with too little sequences by using Fastqc and multiqc results
  logger::log_info("Making sure the number of sequences is enough")
  multiqc = order_by_sampleid(multiqc, 1, sampleid)
  if (is.null(multiqc)) {
    erromsg = paste("sample names in multiqc results table don't match sampleID")
    logger::log_error(erromsg)
    stop(erromsg)
  }
    
  logger::log_info("Minimal number of bases per sequenced library = {min_nbase}")
  good_nbase = check_nseq(multiqc, min_nbase)
  
  takeall[!good_nbase] = paste(takeall[!good_nbase], "Not enough reads.")
  good = good & good_nbase
  
  # Filtering with a-typical GC percentage
  logger::log_info("Minimal GC content = {min_gc}")
  logger::log_info("Maximal GC content = {max_gc}")
  good_gc = check_gc(multiqc, min_gc, max_gc)
  takeall[!good_gc] = paste(takeall[!good_gc], "a-typical GC content.")
  good = good & good_gc
  
  # Using kraken2 results to make sure that the samples we take for MTBseq are 
  # Mycobacterium tuberculosis complex. Otherwise, in the comparative analysis part,
  # many variants are not covered by the sample which is not MTBC. As a result,
  # these variants are filtered out, and the number of variants remaining in the
  # anaylsis is so small that all samples appear to be on the same clustser.
  kraken = order_by_sampleid(kraken, 1, sampleid)
  if (is.null(kraken)) {
    erromsg = paste("sample names in kraken summary table don't match sampleID")
    logger::log_error(erromsg)
    stop(erromsg)
  }
  
  logger::log_info("Comparing kraken2 results to typical results for pure Mycobacterium tuberculosis complex")
  logger::log_info("Minimal percentage of reads annotated as genus=Mycobacterium:\t{Mycobacterium_cutoff}")
  logger::log_info("Minimal percentage of reads annotated as species-complex=Mycobacterium:\tMTBC_cutoff")
  logger::log_info("Minimal percentage of reads annotated as species=Mycobacterium tuberculosis:\t{Mtb_cutoff}")
  
  # Checking genus level annotation
  level = "genus"
  genus = taxonomy_name(kraken, level = level)
  taxon = "Mycobacterium"
  good_genus = check_taxonomy_name(kraken, level = level, taxon =taxon)
  takeall[!good_genus] = paste(takeall[!good_genus], 
                          sapply(genus[!good_genus], bad_taxonomy_name_flag, level = level))
  good = good & good_genus
  good_genus_ratio = check_taxonomy_ratio(kraken, level = level, cutoff = Mycobacterium_cutoff)
  x = good_genus & (!good_genus_ratio)
  takeall[x] = paste(takeall[x], 
                     bad_taxonomy_ratio_flag(taxon = taxon,  cutoff = Mycobacterium_cutoff))
  good = good & good_genus_ratio
  
  # Checking species-complex OR species level annotation
  level = "species-complex"
  if (length(grep(level, names(kraken))) >=2) { 
    species_complex = taxonomy_name(kraken, level = level)
    taxon = "Mycobacterium tuberculosis complex"
    good_species_complex = check_taxonomy_name(kraken, level = level, 
                                               taxon = taxon)
    takeall[!good_species_complex] = paste(takeall[!good_species_complex], 
                sapply(species_complex[!good_species_complex], 
                       bad_taxonomy_name_flag, level = level))
    good = good & good_species_complex
    
    good_species_complex_ratio = check_taxonomy_ratio(kraken, level = level, cutoff = MTBC_cutoff)
    x = good_species_complex & (!good_species_complex_ratio)
    takeall[x] = paste(takeall[x], 
                       bad_taxonomy_ratio_flag(taxon = taxon, cutoff = MTBC_cutoff))
    good = good & good_species_complex_ratio
    
  } else {
    level = "species"
    species = taxonomy_name(kraken, level = level)
    taxon = "Mycobacterium tuberculosis"
    good_species = check_taxonomy_name(kraken, level = level, taxon =taxon)
    takeall[!good_species] = paste(takeall[!good_species], 
                                 sapply(species[!good_species], bad_taxonomy_name_flag, level = level))
    good = good & good_species
    good_species_ratio = check_taxonomy_ratio(kraken, level = level, cutoff = Mycobacterium_cutoff)
    x = good_species & (!good_species_ratio)
    takeall[x] = paste(takeall[x], 
                       bad_taxonomy_ratio_flag(taxon = taxon,  cutoff = Mycobacterium_cutoff))
    good = good & good_species_ratio
  }

  return(data.frame(ID = sampleid$ID, good = good, details=takeall))
}
  
  
  
  
  
  
  
  
  
  
  