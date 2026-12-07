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
#' @param pipeline_dir Path to the root of the tbprism package / pipeline
#'   installation, used to retrieve version information.
#' @param project_dir Path to this sequencing run's project directory.
#' @param mtbseq_steps `data.frame` describing the ordered MTBseq steps and
#'   their expected output files, as read from `MTBseq_steps.tsv`.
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
# For each sample, the Snakemake workflow creates one vcf file with every
# mutation identified relative to the reference genome, in resistance-
# relevant genomic regions, annotated with SNPeff. (An earlier design used
# two vcf files per sample - one pre-filtered to "not yet in the catalog"
# via bcftools isec, one with everything - but bcftools isec matches by
# genomic position only, not the full position+ref+alt signature these
# catalogs are keyed by, so it could silently exclude a sample's own
# distinct mutation from the "new" file whenever the catalog already held
# a different allele at that position. R's own exact-signature filtering
# in find_new_mutations() does the real "is this new" decision correctly
# on its own, so a single file covering everything is both simpler and
# correct.)
#
# Here, we first add any genuinely new mutations and variants found in
# this file to the catalog, then create a resistance report for each
# sample based on the same file.
#
# ---------------------------------------------------------------------------
# This is the decomposed version of step_resistance(): the same 16 numbered
# sections from the original single function, now each its own named
# function in step_resistance_helpers_new.R. step_resistance() itself is
# just the orchestrator, calling them in order - same role run_pipeline()
# plays for the whole pipeline.
#################################################################

step_resistance <- function(config,
                            snakemakefile,
                            pipeline_dir,
                            project_dir, 
                            mtbseq_steps) {

  step_name = "Step: Drug resistance"

  # 1-2. Get metadata, and skip samples that already have a resistance report
  res_dir = suppressWarnings(normalizePath(file.path(
    project_dir, config$dirs$this_project$resistance)))
  metadata = get_pending_resistance_samples(project_dir, config, res_dir, step_name)
  if (nrow(metadata) == 0)
    return(invisible())

  # 3. Find variant sites, relative to reference genome, in
  # resistance-associated regions. 
  # 
  # Checking if variants were already found
  var_files = get_resistance_variant_files(project_dir, config, metadata,
                                            snakemakefile, step_name,
                                           mtbseq_steps[mtbseq_steps$TBstep == "TBrefine",],
                                           pipeline_dir)

  # 4. Create results directory
  druglist = c(config$drugs$first_line,
               config$drugs$second_line)
  resistance_dir = file.path(project_dir,
                                config$dirs$this_project$resistance)
  io_create_dirs(resistance_dir)

  # 5. Reading global catalog files
  catalogs = load_resistance_catalogs(config, pipeline_dir)

  # 6. Reading the current local catalogs and adding any new mutations found
  # in this run's samples. local_vcatalog_file and local_mutfile are both
  # read and rewritten inside update_local_mutation_catalogs(), so this
  # whole call is locked: without it, two concurrent runs could each read
  # the same old catalog, independently compute their own "new mutations",
  # and whichever writes last would silently overwrite (lose) the other's
  # additions. That lost-update risk is specific to this read-modify-write
  # pair - it doesn't apply to sample_mut_file (append-only, see step 15) or
  # to the per-sample reports in all_res_dir (each write is this run's own
  # data, never a merge of a shared read, see step 16), so those are locked
  # separately and more narrowly rather than folded into this same lock.
  catalog_update = io_with_lock(file.path(catalogs$catalog_dir, ".local_catalog"), 
                                function() {
    update_local_mutation_catalogs(
      local_vcatalog_file = catalogs$local_vcatalog_file,
      local_mutfile = catalogs$local_mutfile,
      who_vcatalog = catalogs$who_vcatalog,
      who_mutations = catalogs$who_mutations,
      var_files = var_files,
      res_region = catalogs$res_region,
      druglist = druglist,
      h37rv = catalogs$h37rv,
      config = config
    )
  })
  vcatalog = catalog_update$vcatalog
  mcatalog = catalog_update$mcatalog

  # 7. For each sample, identifying the resistance mutations it has
  mutations = find_sample_mutations(metadata, var_files, mcatalog,
                                    catalogs$res_region, catalogs$h37rv,
                                    config$parameters$nc)

  # 8. Comparing to a table of all mutations previously found in all samples
  sample_mut_compare = compare_mutations_to_all_samples(metadata, mutations,
                                                        catalogs$all_sample_mut)

  # 9. Assigning each mutation its resistance confidence grade with respect
  # to each drug
  mutations = grade_sample_mutations(mutations, mcatalog, vcatalog, catalogs$res_region)

  # 10-12. Finding uncovered regions, getting lineage information, and
  # summarizing resistance to each drug for every sample
  resistance = summarize_sample_resistance(metadata, mutations, project_dir,
                                           config, catalogs$res_region,
                                           vcatalog, druglist)

  # 13. Compare to previous results, if they exist, and decide (per policy)
  # which samples' results should be written to the shared archive
  # Created first: on the first run into a new master_dir it doesn't exist
  # yet, and normalizePath() then warned "No such file or directory".
  all_res_dir = file.path(config$dirs$master_dir, config$dirs$all$resistance)
  io_create_dirs(all_res_dir)
  all_res_dir = normalizePath(all_res_dir)
  # metadata is deliberately left as-is here (not narrowed to `ids`): every
  # sample this run computed a resistance result for still gets its own
  # project-level report below, regardless of whether update policy
  # excluded it from the shared archive - see resolve_resistance_updates().
  ids = resolve_resistance_updates(metadata, resistance, all_res_dir,
                                   config, druglist)

  # 14. Writing resistance reports
  write_project_resistance_reports(metadata, resistance, res_dir, config,
                                   druglist, pipeline_dir)

  # 15. Updating a table of all mutations in all samples
  update_sample_mutation_table(ids, sample_mut_compare, catalogs$sample_mut_file)

  # 16. Writing the report to a directory with results for all samples so far
  write_master_resistance_reports(ids, resistance, all_res_dir, config,
                                  druglist, pipeline_dir)

  return(invisible())
}
