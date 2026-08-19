#' Identify resistance mutations and predict drug susceptibility
#'
#' Runs the Snakemake variant-calling workflow to find mutations in
#' resistance-relevant genomic regions, annotates novel mutations with SnpEff,
#' updates the local mutation catalog, and produces a per-sample resistance
#' report for each drug in `config$drugs`. Predictions follow WHO catalogue
#' grading rules including epistasis adjustments for BDQ/CFZ (Rv0678/mmpL5)
#' and AMK/KAN (eis). Previous results are compared and handled according to
#' `config$parameters$update_policy$resistance`.
#'
#' @param config Named list of pipeline configuration loaded from the YAML
#'   files in `inst/dependencies/` (see [load_config()]).
#' @param snakemakefile Path to the Snakefile used for variant calling.
#'
#' @return Invisibly returns `NULL`.
#' @export
#################################################################
#
# Finding resistance associated mutations and predicting resistance accordingly:
#
# The prediction of resistance is based on a catalog of resistance associated mutations,
# plus a set of additional rules, published by the WHO.
# The catalog is divided into two parts:
# 1. A catalog of variants.
# 2. A catalog of mutations.
#
# Each variant has a certain effect on the relevant gene, and a confidence grade
# assigned to it. An example of a variant is rpoB Ser441Leu.
#
# There may be several mutations leading to the same variant.
#
# The variant catalogs are stored in the variant catalog files:
# one with the original WHO catalog, and one with variants from local samples
# that did not appear in the original one.
#
# The mutations are storted in the vcf files: the original WHO one and the one with
# the local new mutations.
#
# Each mutation has a unique ID, in order to keep track
# on which sample has which mutation.
#
# Each mutation has a 'signature' which is composed of the genomic position,
# The reference allele and the alternative allele. These signatures are used to
# identify mutations.
#
# For each sample, creating two vcf files, resulting with mutatations identified
# relative to the reference genome, in resistance-relevant genomic regions.
#
# 1. A vcf file with mutations which do not appear in the catalog of mutations.
# This vcf file is annotated with SNPeff which predicts the effect on the gene.
# The mutations in this file lead to variants which are either present of absent
# from the catalog of variants.
#
# 2. A vcf file with all mutations in resistance-relevant genomic regions,
# including the mutations in the first file. These mutations are not annotated.
#
# Here, we first add the new mutations and variants from the first vcf files
# to the catalog,
# Than we create a resistance report for each sample, based on the second vcf files.

#################################################################

step_resistance <- function(config, 
                            snakemakefile, 
                            pipeline_dir,
                            project_dir) {
  
  step_name = "Step: Drug resistance"

  # 1. Get metadata
  metadatafile = file.path(project_dir,
                           config$dirs$this_project$mtbseq_dir,
                           config$filenames$mtbseq_sampleid)
  metadata = io_read_table(filename = metadatafile, header = FALSE)
  names(metadata)[1] = "ID"


  # 2. Check if we need to run this step, or we already have the result files
  res_dir = normalizePath(file.path(project_dir,
                                    config$dirs$this_project$resistance))
  for (id in metadata$ID) {
    reportfile = file.path(res_dir,
                  sub("ID", id, config$filenames$resistance))
    if (file.exists(reportfile))
      metadata = metadata[metadata$ID != id, ]
  }
  if (nrow(metadata) == 0)
    return(invisible())
  
  # 3. Find variant sites, relative to reference genome, in resistance-associated
  # regions
  

  # Checking if variants were already found

  # Vcf files containing only new mutations in resistance relevant regions, annotated.
  newvar_files = io_list_input_files(
    file.path(project_dir, 
              config$dirs$this_project$resvar$new_resvar),
    patterns = config$filename_patterns$resvar$newvar_pattern,
    step_name = step_name)

  # Making sure each sample has exactly one file
  newvar_files = sort_files_by_id(ID = metadata$ID,
                                  filelist = newvar_files,
                                  mustall = FALSE)

  # Vcf files containing all mutations in resistance relevant regions
  allvar_files = io_list_input_files(
    file.path(project_dir, 
              config$dirs$this_project$resvar$all_resvar),
    patterns = config$filename_patterns$resvar$allvar_pattern,
    step_name = step_name)

  # Making sure each sample has exactly one file
  allvar_files = sort_files_by_id(ID = metadata$ID,
                                  filelist = allvar_files,
                                  mustall = FALSE)
  
  
  if (length(newvar_files) < nrow(metadata) | length(allvar_files) < nrow(metadata)) {
    io_run_snakemake(env = config$conda_env$snakemake,
                     snakefile = snakemakefile,
                     nc = config$parameters$nc)
    
    newvar_files = io_list_input_files(
      file.path(project_dir, 
                config$dirs$this_project$resvar$new_resvar),
      patterns = config$filename_patterns$resvar$newvar_pattern,
      step_name = step_name)
    newvar_files = sort_files_by_id(ID = metadata$ID,
                                    filelist = newvar_files,
                                    mustall = TRUE)
    
    allvar_files = io_list_input_files(
      file.path(project_dir, 
                config$dirs$this_project$resvar$all_resvar),
      patterns = config$filename_patterns$resvar$allvar_pattern,
      step_name = step_name)
    allvar_files = sort_files_by_id(ID = metadata$ID,
                                    filelist = allvar_files,
                                    mustall = TRUE)
  }
  
  # 4. Create results directory
  druglist = c(config$drugs$first_line,
               config$drugs$second_line)

  resistance_dir = file.path(project_dir,
                                config$dirs$this_project$resistance)
  io_create_dirs(resistance_dir)

  # 5. Reading global catalog files
  catalog_dir = normalizePath(
    file.path(config$dirs$master_dir, config$dirs$all$resmut_dir))

  # A file with genomic regions associated with resistance
  res_region = io_read_table(normalizePath(file.path(
    catalog_dir,
    config$filenames$resmut_catalg$regions)))

  # Tables with variants and their association with resistance (static WHO
  # reference catalog - never written to by this function, so no lock needed
  # to read it).
  who_vcatalog = io_read_table(normalizePath(file.path(
    catalog_dir,
    config$filenames$resmut_catalg$whotable)))
  who_vcatalog = mut_table_uniform_names(who_vcatalog)

  local_vcatalog_file = normalizePath(file.path(
    catalog_dir,
    config$filenames$resmut_catalg$localtable))

  # vcf files of the mutations in the catalog, and their associated variants.
  # (Seveal mutations can be associated with one variance. For example, several SNPs
  # can cause the same amino-acid change).
  who_mutfile = normalizePath(file.path(
    catalog_dir,
    config$filenames$resmut_catalg$whovcf))
  who_vcf = io_read_vcf(who_mutfile)
  who_mutations = data.frame(vcfR::getFIX(who_vcf, getINFO = TRUE))

  local_mutfile = normalizePath(file.path(
    catalog_dir,
    config$filenames$resmut_catalg$localvcf))

  # MTBC reference genome
  reffile = normalizePath(
    file.path(config$dirs$master_dir, config$filenames$ref_genome))
  h37rv = Biostrings::readDNAStringSet(reffile)

  # A file listing for all local samples, which mutations each sample has.
  # This read is only used for the informational comparison in step 8 below;
  # if another run adds rows between this read and step 15's append, the
  # worst case is a same-mutation warning being missed, not data loss - so
  # it does not need to be inside a lock.
  sample_mut_file = normalizePath(file.path(catalog_dir,
                                  config$filenames$resmut_catalg$mutations2samples))
  all_sample_mut = io_read_table(sample_mut_file)

  # 6. Reading the current local catalogs and adding any new mutations found
  # in this run's samples (from annotated vcf files; the annotation was done
  # with SNPeff).
  #
  # local_vcatalog_file and local_mutfile are both read here and rewritten a
  # few lines down, so this whole block is locked: without it, two
  # concurrent runs could each read the same old catalog, independently
  # compute their own "new mutations", and whichever writes last would
  # silently overwrite (lose) the other's additions. That lost-update risk
  # is specific to this read-modify-write pair - it doesn't apply to
  # sample_mut_file (append-only, see step 15) or to the per-sample reports
  # in all_res_dir (each write is this run's own data, never a merge of a
  # shared read, see step 16), so those are locked separately and more
  # narrowly rather than folded into this same lock.
  catalog_update = io_with_lock(file.path(catalog_dir, ".local_catalog"), function() {

    local_vcatalog = io_read_table(local_vcatalog_file)
    local_vcatalog = mut_table_uniform_names(local_vcatalog)
    vcatalog = rbind(who_vcatalog, local_vcatalog)
    vcatalog = vcatalog[!duplicated(vcatalog$variant), ]

    local_vcf = io_read_vcf(local_mutfile)
    local_mutations = data.frame(vcfR::getFIX(local_vcf, getINFO = TRUE))

    # mutation signature for the mutations in the WHO catalog
    who_signature = get_mutation_signature(who_mutations)
    local_signature = get_mutation_signature(local_mutations)
    old_signature = c(who_signature, local_signature)

    # Finding new mutations
    newv_table <- vcatalog[0, ] # New mutations with variants not in the catalog of variants
    oldv_table <- vcatalog[0, ] # New mutations with variants already in the catalog of varaiants.

    for (f in newvar_files) {
      logger::log_info("Reading ", basename(f), "\n")
      vcf = io_read_vcf(f)
      if (is.null(vcf)) next
      new_mutations = find_new_mutations(vcf,
                                         ignore_signature = old_signature,
                                         res_region = res_region,
                                         vcatalog = vcatalog,
                                         LoF = config$resistance$LoF_grade2,
                                         drugs = names(druglist),
                                         h37rv)

      if (is.null(new_mutations)) next

      newv_table = rbind(newv_table, new_mutations$newv_table)
      oldv_table = rbind(oldv_table, new_mutations$oldv_table)
    }
    oldv_signature = get_mutation_signature(oldv_table)
    oldv_table = oldv_table[!duplicated(oldv_signature), ]
    newv_signature = get_mutation_signature(newv_table)
    newv_table = newv_table[!duplicated(newv_signature), ]

    # Updating the catalog of variants
    io_write_tsv(df = newv_table, filename = local_vcatalog_file,
                append = T, col.names = F)
    vcatalog = rbind(vcatalog, newv_table)

    # Updating the catalog of mutations
    newm_table = rbind(newv_table, oldv_table)
    if (nrow(newm_table) > 0) {
      newm_signature = get_mutation_signature(newm_table)
      newm_table = newm_table[!duplicated(newm_signature), ]
      mtable = update_mut_table(newm_table = newm_table, oldm_table = local_mutations)
      io_write_vcf(vcfmeta = local_vcf@meta,
                   vcffix = mtable,
                   vcffile = local_mutfile)
      mcatalog = rbind(who_mutations, mtable)
    } else
      mcatalog = rbind(who_mutations, local_mutations)

    list(vcatalog = vcatalog, mcatalog = mcatalog)
  })
  vcatalog = catalog_update$vcatalog
  mcatalog = catalog_update$mcatalog


  # 7. For each sample, identifying the resistance mutations it has
  mutations = parallel::mclapply(metadata$ID, function(id) {
    logger::log_info("Reading ", basename(allvar_files[id]), "\n")

    vcf = io_read_vcf(allvar_files[id], verbose = F)
    vcfinfo = parse_vcfinfo(vcf)

    # For each sample, finding which mutations it has
    vcfinfo = find_mutations_in_mcatalog(vcfinfo,
                    mcatalog = mcatalog,
                    res_region,
                    h37rv)
    return(vcfinfo)
  }, mc.cores = get_n_cores(config$parameters$nc))
  names(mutations) = metadata$ID
  
  # 8. Comparing to a table of all mutations previously found in all samples:
  # Checking if the sample-mutation combination appear in the table
  # containing all samples and all mutations found in them so far.
  # If the table already contains this sample, and the set of mutations is 
  # different, a warning will be displayed and the update policy will determine
  # what to do.
  sample_mut_compare = lapply(metadata$ID, function(id)
    compare_sample_mut_to_all(samplename = id, 
                            mutation_id = mutations[[id]]$ID,
                            all_sample_mut)
  )
  names(sample_mut_compare) = metadata$ID

  # 9. Assigning each mutation it's resistance confidence grade with respect to each drug
  mutations = lapply(mutations, mutations_2_catalog,
                     mcatalog = mcatalog,
                     vcatalog = vcatalog,
                     res_region = res_region)

  # 10. Finding regions uncovered by the sample:
  # These regions may be deleted in the sample's genome.

  Called_dir = normalizePath(file.path(project_dir,
                                       config$dirs$this_project$mtbseq_dir,
                                       "Called"))
  uncovered_files = list.files(Called_dir, pattern = "gatk_position_uncovered", full.names = T)
  uncovered_files = sort_files_by_id(ID = metadata$ID, filelist = uncovered_files, mustall = TRUE)

  uncovered = lapply(uncovered_files, function(f)
    io_read_table(f))
  deletions = lapply(uncovered, get_feature_ablation,
                     res_region = res_region,
                      vcatalog = vcatalog)

  # 11. Getting lineage information, to identify M. canettii isolates which are PZA resistant
  mtbseqdir = normalizePath(file.path(
    project_dir,
    config$dirs$this_project$mtbseq_dir))
  lineagefile = normalizePath(file.path(
    mtbseqdir,
    "Classification",
    config$filenames$lineage))
  lineage = io_read_table(lineagefile)

  # 12. Summarizing resistance to each drug
  resistance = lapply(metadata$ID, function(id)
                      get_resistance(mutations = mutations[[id]],
                                     deletions = deletions[[id]],
                                     drugnames = names(druglist),
                                     highlevel_res = config$resistance$highlevel_res,
                                     LoF_grade2 = config$resistance$LoF_grade2,
                                     res_region = res_region,
                                     lineage = lineage[lineage$SampleID == id,]))
  names(resistance) = metadata$ID


  # 13. Compare to previous results, if they exist
  all_res_dir = normalizePath(file.path(config$dirs$master_dir,
                                    config$dirs$all$resistance))
  
  difflist = lapply(metadata$ID, function(id) {
    new_res  = resistance[[id]]

    # A file with previous resistance report for this sample
    f =  config$filenames$resistance
    f = gsub("ID", id, f)
    f = suppressWarnings(
      normalizePath(
        file.path(all_res_dir, f)))
    if (file.exists(f)) {
      old_res = io_read_resistance(f, druglist = druglist)
      # Getting a list of difference between new and old results
      difflist = compare_resistance_report(old_res = old_res, new_res = new_res)
      return(difflist)
    } else return(NULL)
  })
  names(difflist) = metadata$ID
  difflist = difflist[sapply(difflist, length) >0]
  
  # If there are differences between previous and current resistance results 
  # of one or more samples, we inform the user, and either replace the 
  # previous ones or leave them according to policy.
  ids = metadata$ID
  if (length(difflist) >0) {
    update_policy = config$parameters$update_policy$resistance
    msg = paste("Resistance results for the following samples are different than previous ones:")
    
    # List of IDs for which to write the new results into a directory with all 
    # results of all samples. According to update policy, this list includes or
    # exclude the samples for which there are differences.
    ids = ids_4_resistance_update(ids = metadata$ID,
                                  msg = msg,
                                  difflist,
                                  update_policy = config$parameters$update_policy$resistance)

    for (id in names(difflist))
    msg = c(msg, "\n", paste0(id, ":"), difflist[[id]])
    msg = paste(msg, collapse= "\n")
    logger::log_info(msg)
    metadata = metadata[metadata$ID %in% ids,]
  } 

  # 14. Writing resistance reports
  for (id in metadata$ID) {
    f = file.path(res_dir,
                  sub("ID", id, config$filenames$resistance))
    io_write_res_report(resistance = resistance[[id]],
                        resistancefile = f,
                        samplename = id,
                        druglist = druglist, 
                        pipeline_dir = pipeline_dir)
  }

  # 15. Updating a table of all mutations in all samples. sample_mut_file is
  # append-only and shared across every project's run, so this is locked to
  # stop two processes' appends from interleaving mid-write - it doesn't
  # need to span back to the step-5 read, since appending never overwrites
  # rows another process already added.
  io_with_lock(sample_mut_file, function() {
    for (id in ids)
      io_write_tsv(sample_mut_compare[[id]]$new_mut,
                   filename = sample_mut_file, col.names = FALSE, append = TRUE)
  })

  
  # 16. Writing the report to a directory with results for all samples so
  # far. Unlike the catalogs above, each write here is only ever this run's
  # own freshly-computed result for one sample - it never merges in a
  # shared read, so there's no lost-update risk. The only remaining race is
  # the same sample ID being written by two runs at once (already an edge
  # case the step-2 pre-check mostly avoids); locking per target file
  # (rather than one lock for the whole all_res_dir) catches that without
  # serializing writes for different sample IDs against each other.
  for (id in ids) {
    f = file.path(all_res_dir,
                    sub("ID", id, config$filenames$resistance))
    io_with_lock(f, function()
      io_write_res_report(resistance = resistance[[id]],
                          resistancefile = f,
                          samplename = id,
                          druglist = druglist,
                          pipeline_dir = pipeline_dir)
    )
  }

  return(invisible())
}


