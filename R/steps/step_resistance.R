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

step_resistance <- function(config, snakemakefile) {
  # step_name = "Step: Drug resistance"
  # message(step_name)

  # 1. Get metadata
  metadatafile = file.path(config$dirs$this_project$project_dir,
                           config$filenames$mtbseq_sampleid)
  metadata = io_read_table(filename = metadatafile, header = FALSE)
  names(metadata)[1] = "ID"

  # 2. Find variant sites, relative to reference genome, in resistance-associated
  # regions
  io_run_snakemake(env = config$conda_env$snakemake,
                   snakefile = snakemakefile,
                   nc = config$parameters$nc)

  # 2. Create results directory
  druglist = c(config$drugs$first_line,
               config$drugs$second_line)

  resistance_dir = file.path(config$dirs$this_project$project_dir,
                                config$dirs$this_project$resistance)
  io_create_dirs(resistance_dir)

  # 3. Reading global catalog files
  catalog_dir = normalizePath(
    file.path(getwd(), "..", "..", config$dirs$all$resmut_dir))

  # A file with genomic regions associated with resistance
  res_region = io_read_table(normalizePath(file.path(
    catalog_dir,
    config$filenames$resmut_catalg$regions)))

  # Tables with variants and their association with resistance
  who_vcatalog = io_read_table(normalizePath(file.path(
    catalog_dir,
    config$filenames$resmut_catalg$whotable)))
  who_vcatalog = mut_table_uniform_names(who_vcatalog)

  local_vcatalog_file = normalizePath(file.path(
    catalog_dir,
    config$filenames$resmut_catalg$localtable))
  local_vcatalog = io_read_table(local_vcatalog_file)
  local_vcatalog = mut_table_uniform_names(local_vcatalog)
  vcatalog = rbind(who_vcatalog, local_vcatalog)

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
  local_vcf = io_read_vcf(local_mutfile)
  local_mutations = data.frame(vcfR::getFIX(local_vcf, getINFO = TRUE))

  # mutation signature for the mutations in the WHO catalog
  who_signature = get_mutation_signature(who_mutations)
  local_signature = get_mutation_signature(local_mutations)
  old_signature = c(who_signature, local_signature)

  # MTBC reference genome
  reffile = normalizePath(
    file.path(getwd(), "..", "..", config$filenames$ref_genome))
  h37rv = Biostrings::readDNAStringSet(reffile)

  # A file listing for all local samples, which mutations each sample has
  sample_mut_file = normalizePath(file.path(catalog_dir,
                                  config$filenames$resmut_catalg$mutations2samples))
  all_sample_mut = io_read_table(sample_mut_file)

  # 4. Adding new mutations to the local catalog. The new mutations are
  # read from annotated vcf files. The annotation was done with SNPeff.

  # Vcf files of our samples, with mutation which do not appear in the
  # catalog of mutation.
  newvar_files = io_list_input_files(
    file.path(config$dirs$this_project$resvar$new_resvar),
    patterns = config$filename_patterns$resvar$newvar_pattern)

  newvar_files = sort_files_by_id(ID = metadata$ID,
                                  filelist = newvar_files)

  # Finding new mutations
  newv_table <- vcatalog[0, ] # New mutations with variants not in the catalog of variants
  oldv_table <- vcatalog[0, ] # New mutations with variants already in the catalog of varaiants.

  for (f in newvar_files) {
    logger::log_info(basename(f), "\n")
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


  # 5. For each sample, identifying the resistance mutations it has

  # Vcf files containing all mutations in resistance relevant regions
  allvar_files = io_list_input_files(
    file.path(config$dirs$this_project$resvar$all_resvar),
    patterns = config$filename_patterns$resvar$allvar_pattern)
  # Making sure each sample has exactly one file
  allvar_files = sort_files_by_id(ID = metadata$ID,
                                  filelist = allvar_files,
                                  mustall = TRUE)

  sample_mut = all_sample_mut[0,]
  mutations = lapply(metadata$ID, function(id) {
    logger::log_info(basename(allvar_files[id]), "\n")

    vcf = io_read_vcf(allvar_files[id], verbose = F)
    vcfinfo = parse_vcfinfo(vcf)

    # For each sample, finding which mutations it has
    vcfinfo = find_mutations_in_mcatalog(vcfinfo,
                    mcatalog = mcatalog,
                    res_region,
                    h37rv)

    # Checking if the sample-mutation combination appear in the table
    # containing all samples and all mutations found in them so far.
    # If only some of them do, it will cause an error.
    # getting a list of new combinations only.
    new_sample_mut = check_sample_mut_in_all(samplename = id,
                                             vcfinfo$ID,
                                             all_sample_mut)
    sample_mut <<- rbind(sample_mut, new_sample_mut)
    return(vcfinfo)
  })
  names(mutations) = metadata$ID

  # 6. Updating a table of all mutations in all samples
  io_write_tsv(sample_mut, filename = sample_mut_file, col.names = FALSE, append = TRUE)

  # 7. Assigning each mutation it's resistance confidence grade with respect to each drug
  mutations = lapply(mutations, mutations_2_catalog,
                     mcatalog = mcatalog,
                     vcatalog = vcatalog,
                     res_region = res_region)

  # 8. Finding regions uncovered by the sample:
  # These regions may be deleted in the sample's genome.

  Called_dir = normalizePath(file.path(config$dirs$this_project$project_dir,
                                             config$dirs$this_project$mtbseq_dir,
                                             "Called"))
  uncovered_files = list.files(Called_dir, pattern = "gatk_position_uncovered", full.names = T)
  uncovered_files = sort_files_by_id(ID = metadata$ID, filelist = uncovered_files, mustall = TRUE)

  uncovered = lapply(uncovered_files, function(f)
    io_read_table(f))
  deletions = lapply(uncovered, get_feature_ablation,
                     res_region = res_region,
                      vcatalog = vcatalog)

  # 9. Getting lineage information, to identify M. canettii isolates which are PZA resistant
  mtbseqdir = normalizePath(file.path(
    config$dirs$this_project$project_dir,
    config$dirs$this_project$mtbseq_dir))
  lineagefile = normalizePath(file.path(
    mtbseqdir,
    "Classification",
    config$filenames$lineage))
  lineage = io_read_table(lineagefile)

  # 10. Summarizing resistance to each drug
  resistance = lapply(metadata$ID, function(id)
                      get_resistance(mutations = mutations[[id]],
                                     deletions = deletions[[id]],
                                     druglist = names(druglist),
                                     highlevel_res = config$resistance$highlevel_res,
                                     LoF_grade2 = config$resistance$LoF_grade2,
                                     res_region = res_region,
                                     lineage = lineage[lineage$SampleID == id,]))
  names(resistance) = metadata$ID

  # 11. Writing resistance reports
  res_dir = config$dirs$this_project$resistance
  for (id in metadata$ID) {
    f = file.path(res_dir,
                  sub("ID", id, config$filenames$resistance))
    io_write_res_report(resistance = resistance[[id]],
                        resistancefile = f,
                        samplename = id,
                        druglist = druglist)
  }

  # 12. Compare to previous results, if they exist
  all_res_dir = normalizePath(file.path("..", "..",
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
  if (length(difflist) >0) {
    msg = paste("Resistance results for the following samples are different than previous ones:")
    ids = ids_4_resistance_update(ids = metadata$ID,
                                  msg = msg,
                                  difflist,
                                  update_policy = config$parameters$update_policy$resistance)

    for (id in names(difflist))
    msg = c(msg, "\n", paste0(id, ":"), difflist[[id]])
    msg = paste(msg, collapse= "\n")
    logger::log_info(msg)
    ids = update_resistance(ids = metadata$ID,
                            msg = msg,
                            difflist = difflist,
                            update_policy = config$parameters$update_policy$resistance)
  }


  for (id in metadata$ID) {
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

      # Deciding what to do in case of previous results that differ from
      # the current ones
      if (length(difflist) >0) {
        msg = paste("Resistance results for", id, "are different than previous ones.")
        msg = c(msg, difflist)
        new_res = update_resistance(new_res,
                                    msg,
                                    config$parameters$update_policy$resistance)
      }
    }
  }
  # Writing the report to a directory with results for all samples so far
  for (id in metadata$ID) {
    f = file.path(all_res_dir,
                    sub("ID", id, config$filenames$resistance))
      io_write_res_report(resistance = new_res,
                          resistancefile = f,
                          samplename = id,
                          druglist = druglist)
  }

  return(invisible())
}


