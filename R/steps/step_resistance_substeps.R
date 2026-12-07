# Sub-functions extracted from step_resistance()'s 16 numbered sections.
# Each one is named for what that section already did - nothing here
# changes behavior, it's a straight extraction. The one deliberate,
# called-out difference: find_sample_mutations() takes `nc` (a plain
# thread-count value) instead of the whole `config`, since that's all the
# original code (get_n_cores(config$parameters$nc)) actually used from it -
# same result, smaller/more testable interface.

# 1-2. Reads the MTBseq sample list for this project and drops any sample
# that already has a resistance report in res_dir, so step_resistance()
# only does work for samples that still need it.
get_pending_resistance_samples = function(project_dir, config, res_dir, 
                                          step_name = "Step: Drug resistance") {
  metadatafile = file.path(project_dir,
                           config$dirs$this_project$mtbseq_dir,
                           config$filenames$mtbseq_sampleid)
  if (!file.exists(metadatafile)) {
    msg = paste("You must run MTBseq step before Resistance step.", 
                "Could not find MTBseq step sampleid file.")
    log_abort(step_name = step_name, msg = msg)
  }
  
  metadata = io_read_table(filename = metadatafile, header = FALSE)
  names(metadata) = c("ID", "Lib")

  for (id in metadata$ID) {
    reportfile = file.path(res_dir,
                  sub("ID", id, config$filenames$resistance))
    if (file.exists(reportfile))
      metadata = metadata[metadata$ID != id, ]
  }
  metadata
}

# 3. Finds this run's per-sample resistance-region variant vcf files (one
# per sample, covering all mutations in resistance-relevant regions,
# annotated with SnpEff), running the Snakemake variant-calling workflow
# first if any are still missing.
get_resistance_variant_files = function(project_dir, config, metadata,
                                         snakemakefile, step_name,
                                        mtbseq_steps, pipeline_dir) {
  var_files = io_list_input_files(
    file.path(project_dir,
              config$dirs$this_project$resvar),
    patterns = config$filename_patterns$resvar$var_pattern,
    step_name = step_name)

  # Making sure each sample has exactly one file
  var_files = sort_files_by_id(ID = metadata$ID,
                               filelist = var_files,
                               mustall = FALSE)

  if (length(var_files) < nrow(metadata)) {
    gatkbam_dir = file.path(project_dir,
                            config$dirs$this_project$mtbseq_dir,
                            mtbseq_steps$dir)
     if (!dir.exists(gatkbam_dir)) {
      msg = paste("You must run MTBseq step before Resistance step.",
                  "Could not find MTBseq step", mtbseq_steps$dir, "directory")
      log_abort(step_name = step_name, msg = msg)
    }

    gatkbam_files = lapply(seq_len(nrow(metadata)), function(i) {
      io_list_input_files(gatkbam_dir,
                          patterns = mtbseq_steps$file_pattern |>
                            stringr::str_replace("<sampleid>", metadata$ID[i]) |>
                            stringr::str_replace("<lib>", metadata$Lib[i]),
                          step_name = step_name)})
    missing = metadata$ID[sapply(gatkbam_files, length) ==0]
    if (length(missing) > 0) {
      msg = paste("You must run MTBseq step before Resistance step.",
                  "Could not find MTBseq GATK files for\n", paste(missing, collapse = "\n "))
      log_abort(step_name = step_name, msg = msg)

    }
    io_run_snakemake(env = config$conda_env$snakemake,
                     snakefile = snakemakefile,
                     nc = config$parameters$nc,
                     ref_genome = normalizePath(
                       io_bundled_data_path(config$filenames$ref_genome)),
                     bedfile = normalizePath(file.path(
                       pipeline_dir, "dependencies", "resistance_catalog",
                       config$filenames$resmut_catalg$bedfile)))

    var_files = io_list_input_files(
      file.path(project_dir,
                config$dirs$this_project$resvar),
      patterns = config$filename_patterns$resvar$var_pattern,
      step_name = step_name)
    var_files = sort_files_by_id(ID = metadata$ID,
                                 filelist = var_files,
                                 mustall = TRUE)
  }

  var_files
}

# Creates local_catalog.tab/local.vcf/mutations_in_our_samples.tab (empty,
# header-only) under catalog_dir, if any don't already exist yet - so a
# fresh master_dir doesn't need these created by hand before the first
# ever resistance run.
#
# local_catalog.tab's header is copied directly from the bundled WHO
# variant table, and local.vcf's from the bundled WHO mutation VCF, rather
# than hardcoded separately: their columns must line up exactly (the two
# get rbind()'d together in update_local_mutation_catalogs()), and the
# per-drug *_Conf_Grade column order in the real, historical catalog files
# doesn't match dependencies/drugs.yml's own declaration order (confirmed
# directly - RIF/INH/EMB/PZA/LFX/MXF/... vs. drugs.yml's
# INH/RIF/PZA/EMB/MXF/LZD/...), so deriving it from drugs.yml instead would
# silently create a column-order mismatch against the real WHO table.
#' @noRd
ensure_local_catalog_files = function(catalog_dir, config, pipeline_dir) {
  bundled_catalog_dir = file.path(pipeline_dir, "dependencies", "resistance_catalog")
  local_vcatalog_file = file.path(catalog_dir, config$filenames$resmut_catalg$localtable)
  if (!file.exists(local_vcatalog_file)) {
    header = readLines(file.path(bundled_catalog_dir, config$filenames$resmut_catalg$whotable), n = 1)
    writeLines(header, local_vcatalog_file)
    logger::log_info("Created empty local variant catalog: ", local_vcatalog_file)
  }

  local_mutfile = file.path(catalog_dir, config$filenames$resmut_catalg$localvcf)
  if (!file.exists(local_mutfile)) {
    con = gzfile(file.path(bundled_catalog_dir, config$filenames$resmut_catalg$whovcf), "rt")
    header_lines = character()
    repeat {
      line = readLines(con, n = 1)
      if (length(line) == 0 || !startsWith(line, "#")) break
      header_lines = c(header_lines, line)
    }
    close(con)
    writeLines(header_lines, local_mutfile)
    logger::log_info("Created empty local mutation catalog: ", local_mutfile)
  }

  sample_mut_file = file.path(catalog_dir, config$filenames$resmut_catalg$mutations2samples)
  if (!file.exists(sample_mut_file)) {
    writeLines("samplename\tmutation_id", sample_mut_file)
    logger::log_info("Created empty sample-mutation table: ", sample_mut_file)
  }
}

# 5. Reads the resistance catalog files: the WHO variant/mutation catalogs
# and the genomic-regions file (static reference data, bundled under
# dependencies/resistance_catalog/ - see load_config()'s pipeline_dir),
# the paths to the local variant/mutation catalogs under master_dir (grown
# over time from previously-sequenced samples - read later, inside the
# locked update_local_mutation_catalogs()), and the all-samples mutation
# table.
load_resistance_catalogs = function(config, pipeline_dir) {
  # Created here, not left as an implicit side effect of reading res_region
  # from it (that read moved to dependencies/resistance_catalog/, a
  # separate, bundled location, as of 487eca8) - without this,
  # ensure_local_catalog_files() below crashed with a low-level "cannot
  # open file" writing into a master_dir that's never had a resistance
  # catalog directory created in it before.
  catalog_dir = file.path(config$dirs$master_dir, config$dirs$all$resmut_dir)
  io_create_dirs(catalog_dir)
  catalog_dir = normalizePath(catalog_dir)

  # regions/whotable/whovcf are static, externally-curated reference data
  # with no sensible per-installation default - like the draft-level
  # reference genomes (see io_ensure_mtbseq_ref()), canonical copies ship
  # under dependencies/resistance_catalog/ rather than needing separate
  # setup under every master_dir.
  bundled_catalog_dir = file.path(pipeline_dir, "dependencies", "resistance_catalog")
  res_region = io_read_table(normalizePath(file.path(
    bundled_catalog_dir,
    config$filenames$resmut_catalg$regions)))

  # The three "local" catalog files below all start empty and grow as
  # samples are processed - unlike res_region above, there's no reason a
  # user should have to create these by hand before their first run
  # (previously, all three had to already exist or reading them - here, or
  # inside update_local_mutation_catalogs() - crashed with a confusing,
  # low-level "cannot open the connection" error).
  ensure_local_catalog_files(catalog_dir, config, pipeline_dir)

  # Tables with variants and their association with resistance (static WHO
  # reference catalog - never written to by this function, so no lock
  # needed to read it).
  who_vcatalog = io_read_table(normalizePath(
    file.path(bundled_catalog_dir, config$filenames$resmut_catalg$whotable)))
  who_vcatalog = mut_table_uniform_names(who_vcatalog)
  # The catalog leaves some drugs ungraded for loss-of-function variants the
  # LoF rule covers (e.g. Rv0678 stop codons for CFZ) - see fill_LoF_grades().
  who_vcatalog = fill_LoF_grades(who_vcatalog, config$resistance$LoF_grade2)

  local_vcatalog_file = normalizePath(file.path(
    catalog_dir,
    config$filenames$resmut_catalg$localtable))

  # vcf files of the mutations in the catalog, and their associated variants.
  # (Seveal mutations can be associated with one variance. For example, several SNPs
  # can cause the same amino-acid change).
  who_mutfile = normalizePath(
    file.path(bundled_catalog_dir, config$filenames$resmut_catalg$whovcf))
  who_vcf = io_read_vcf(who_mutfile)
  who_mutations = data.frame(vcfR::getFIX(who_vcf, getINFO = TRUE))

  local_mutfile = normalizePath(file.path(
    catalog_dir,
    config$filenames$resmut_catalg$localvcf))

  # MTBC reference genome
  reffile = normalizePath(io_bundled_data_path(config$filenames$ref_genome))
  h37rv = Biostrings::readDNAStringSet(reffile)

  # A file listing for all local samples, which mutations each sample has.
  sample_mut_file = normalizePath(file.path(catalog_dir,
                                  config$filenames$resmut_catalg$mutations2samples))
  all_sample_mut = io_read_table(sample_mut_file)

  list(
    catalog_dir = catalog_dir,
    res_region = res_region,
    who_vcatalog = who_vcatalog,
    who_mutations = who_mutations,
    local_vcatalog_file = local_vcatalog_file,
    local_mutfile = local_mutfile,
    h37rv = h37rv,
    sample_mut_file = sample_mut_file,
    all_sample_mut = all_sample_mut
  )
}

# Splits a set of newly-found mutations (one row per distinct nucleotide
# signature) into what the mutation catalog needs (every row, unchanged)
# and what the variant catalog needs (one row per distinct variant).
# Several different mutations can cause the same variant - e.g. a
# multi-nucleotide substitution can decompose into several distinct
# position/ref/alt signatures that all happen to annotate to the same
# codon-level protein change, so they share one `variant` value - and each
# of those mutations still needs its own row in the mutation catalog, even
# though the variant they all cause only needs one row in the variant
# catalog.
#
# Bug this guards against (found via real production data, 2026-09-20): a
# single earlier version of update_local_mutation_catalogs() deduped its
# newv_table by `variant` before using it for BOTH catalogs - correct for
# the variant catalog, but it also silently dropped every mutation but the
# first for any variant reached more than one way within the same sample,
# so those dropped mutations were never added to the mutation catalog at
# all. Any later sample whose only matching mutation for that variant was
# one of the dropped ones then failed find_mutations_in_mcatalog()'s
# exact-signature lookup and aborted the whole batch - confirmed directly:
# an MNV block substitution in a real sample decomposed into 4 distinct
# signatures that all annotated to "PPE35_p.AlaMet516ThrThr", 3 of which
# never made it into the catalog.
#
# newv_table: newly-found mutations, one row per distinct position/ref/alt
# signature (already deduped by signature, not yet by variant), with a
# `variant` column. Returns a list with `mutation_rows` (newv_table
# unchanged - the mutation catalog's new rows) and `variant_rows`
# (newv_table deduped by `variant` - the variant catalog's new rows).
split_new_variants_and_mutations = function(newv_table) {
  list(mutation_rows = newv_table,
       variant_rows = newv_table[!duplicated(newv_table$variant), ])
}

# 6. Adding new mutations to the local catalog. var_files are per-sample
# vcf files covering ALL mutations in resistance-relevant regions,
# annotated with SnpEff - find_new_mutations() (called below, per file)
# does its own exact position+ref+alt signature filtering against
# old_signature to work out which of them are actually new; nothing here
# needs to pre-filter to a "new mutations only" file. Must be called while
# holding a lock on the catalog directory - see the comment at its call
# site in step_resistance() for why.
update_local_mutation_catalogs = function(local_vcatalog_file,
                                          local_mutfile,
                                          who_vcatalog,
                                          who_mutations,
                                          var_files,
                                          res_region,
                                          druglist,
                                          h37rv,
                                          config) {

  local_vcatalog = io_read_table(local_vcatalog_file)
  local_vcatalog = mut_table_uniform_names(local_vcatalog)
  vcatalog = rbind(who_vcatalog, local_vcatalog)
  vcatalog = vcatalog[!duplicated(vcatalog$variant), ]

  # vcfR::read.vcfR() directly, not io_read_vcf(): a freshly-bootstrapped
  # (or otherwise still-empty) local.vcf has a valid header but zero
  # records, and io_read_vcf() deliberately returns bare NULL for that
  # case (see its own docs) - which loses local_vcf@meta, needed again
  # below, and breaks getFIX() on the next line outright (confirmed
  # directly: "no slot of name 'group'..." - S4 dispatch failing on a
  # non-vcfR NULL). getFIX() on the real vcfR object handles zero records
  # fine on its own, producing the same 0-row/8-column CHROM/POS/ID/REF/
  # ALT/QUAL/FILTER/INFO shape get_mutation_signature() below needs by
  # name - no separate empty-data.frame fallback needed.
  local_vcf = vcfR::read.vcfR(local_mutfile, verbose = FALSE)
  local_mutations = data.frame(vcfR::getFIX(local_vcf, getINFO = TRUE))

  # mutation signature for the mutations in the WHO catalog
  who_signature = get_mutation_signature(who_mutations)
  local_signature = get_mutation_signature(local_mutations)
  old_signature = c(who_signature, local_signature)

  # Finding new mutations
  newv_table <- vcatalog[0, ] # New mutations with variants not in the catalog of variants
  oldv_table <- vcatalog[0, ] # New mutations with variants already in the catalog of varaiants.

  for (f in var_files) {
    logger::log_info("Reading ", basename(f), "\n")
    vcf = io_read_vcf(f, verbose = F)
    if (is.null(vcf)) next
    new_mutations = find_new_mutations(vcf,
                                       ignore_signature = old_signature,
                                       res_region = res_region,
                                       vcatalog = vcatalog,
                                       LoF = config$resistance$LoF_grade2,
                                       drugs = names(druglist),
                                       h37rv)

    if (is.null(new_mutations)) next

    # rbind_by_name(), not rbind(): even when column names match, rbind()
    # with a zero-row first argument doesn't reorder to match its column
    # order if the second argument's columns come in a different order -
    # it silently takes the second argument's order instead. Not
    # dplyr::bind_rows() either - it aligns by name too, but errors if the
    # same column has a different type between the two tables, where
    # rbind() just coerces.
    newv_table = rbind_by_name(newv_table, new_mutations$newv_table)
    oldv_table = rbind_by_name(oldv_table, new_mutations$oldv_table)
  }
  oldv_signature = get_mutation_signature(oldv_table)
  oldv_table = oldv_table[!duplicated(oldv_signature), ]
  newv_signature = get_mutation_signature(newv_table)
  newv_table = newv_table[!duplicated(newv_signature), ]

  # Splitting into the two different tables update_local_mutation_catalogs()
  # writes: the mutation catalog needs one row per distinct mutation
  # (nucleotide signature), even when several different mutations cause
  # the same variant - the variant catalog needs exactly the opposite, one
  # row per distinct variant, regardless of how many mutations cause it.
  # newv_table (still one row per distinct signature at this point) is
  # exactly what the mutation catalog needs, captured here before the
  # variant-level dedup right below - see split_new_variants_and_mutations()
  # for why deduping newv_table by variant first, then reusing it for both
  # purposes, silently dropped real mutations from the mutation catalog.
  split = split_new_variants_and_mutations(newv_table)
  new_mutations_table = split$mutation_rows
  newv_table = split$variant_rows

  # Updating the catalog of variants
  io_write_tsv(df = newv_table, filename = local_vcatalog_file,
              append = T, col.names = F)
  vcatalog = rbind(vcatalog, newv_table)

  # Updating the catalog of mutations
  newm_table = rbind(new_mutations_table, oldv_table)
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
}

# 7. For each sample, reading its all-mutations vcf and finding which
# mutations (from mcatalog) it has. Parallelized across samples.
find_sample_mutations = function(metadata, var_files, mcatalog, res_region, h37rv, nc) {
  mutations = parallel::mclapply(metadata$ID, function(id) {
    # logger::log_info("Reading ", basename(var_files[id]), "\n")

    vcf = io_read_vcf(var_files[id], verbose = F)
    vcfinfo = parse_vcfinfo(vcf)

    # For each sample, finding which mutations it has
    vcfinfo = find_mutations_in_mcatalog(vcfinfo,
                    mcatalog = mcatalog,
                    res_region,
                    h37rv)
    return(vcfinfo)
  }, mc.cores = get_n_cores(nc))
  names(mutations) = metadata$ID
  mutations
}

# 8. Comparing to a table of all mutations previously found in all samples:
# checking if the sample-mutation combination appears in the table
# containing all samples and all mutations found in them so far. If the
# table already contains this sample, and the set of mutations is
# different, a warning will be displayed and the update policy will
# determine what to do (see resolve_resistance_updates()).
compare_mutations_to_all_samples = function(metadata, mutations, all_sample_mut) {
  sample_mut_compare = lapply(metadata$ID, function(id)
    compare_sample_mut_to_all(samplename = id,
                            mutation_id = mutations[[id]]$ID,
                            all_sample_mut)
  )
  names(sample_mut_compare) = metadata$ID
  sample_mut_compare
}

# 9. Assigning each mutation its resistance confidence grade with respect to
# each drug.
grade_sample_mutations = function(mutations, mcatalog, vcatalog, res_region) {
  lapply(mutations, mutations_2_catalog,
        mcatalog = mcatalog,
        vcatalog = vcatalog,
        res_region = res_region)
}

# 10-12. Finding regions uncovered by the sample (these may be deleted in
# the sample's genome), getting lineage information (to identify M.
# canettii isolates, which are intrinsically PZA resistant), and
# summarizing resistance to each drug for every sample.
summarize_sample_resistance = function(metadata, mutations, project_dir,
                                       config, res_region, vcatalog, druglist) {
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

  mtbseqdir = normalizePath(file.path(
    project_dir,
    config$dirs$this_project$mtbseq_dir))
  lineagefile = normalizePath(file.path(
    mtbseqdir,
    "Classification",
    config$filenames$lineage))
  lineage = io_read_table(lineagefile)

  resistance = lapply(metadata$ID, function(id)
                      get_resistance(mutations = mutations[[id]],
                                     deletions = deletions[[id]],
                                     drugnames = names(druglist),
                                     highlevel_res = config$resistance$highlevel_res,
                                     LoF_grade2 = config$resistance$LoF_grade2,
                                     res_region = res_region,
                                     lineage = lineage[lineage$SampleID == id,]))
  names(resistance) = metadata$ID
  resistance
}

# 13. Compares each sample's newly-computed resistance result to any
# previous result on file in the master resistance archive, and - if there
# are differences - decides (per config$parameters$update_policy$resistance)
# which sample IDs should have their results written into the shared
# archive. Returns only that (possibly narrowed) list of IDs, for the two
# shared-archive write steps that follow (steps 15-16) - NOT a narrowed
# metadata: every sample this run actually computed a resistance result
# for still gets its own project-level report (step 14) regardless of
# whether update policy excluded it from the shared archive, so narrowing
# metadata here (an earlier version of this function did, and a caller
# reused it for step 14 too) would silently drop that sample's report from
# the project's own output and leave it looking permanently "pending" on
# every future run of this project.
resolve_resistance_updates = function(metadata,
                                      resistance, 
                                      all_res_dir, 
                                      config, 
                                      druglist) {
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
      difflist = compare_resistance_report(old_res = old_res, 
                                           new_res = new_res)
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
  }

  ids
}

# 14. Writes each sample's resistance report into this project's own
# results directory.
write_project_resistance_reports = function(metadata, resistance, res_dir,
                                            config, druglist, pipeline_dir) {
  for (id in metadata$ID) {
    f = file.path(res_dir,
                  sub("ID", id, config$filenames$resistance))
    io_write_res_report(resistance = resistance[[id]],
                        resistancefile = f,
                        samplename = id,
                        druglist = druglist,
                        res_catalog = config$resistance$res_catalog,
                        pipeline_dir = pipeline_dir)
    io_write_res_table(resistance = resistance[[id]],
                       tablefile = file.path(res_dir, sub("ID", id, config$filenames$resistance_table)),
                       samplename = id,
                       druglist = druglist,
                       res_catalog = config$resistance$res_catalog,
                       pipeline_dir = pipeline_dir)
  }
}

# 15. Updating a table of all mutations in all samples. sample_mut_file is
# append-only and shared across every project's run, so this is locked to
# stop two processes' appends from interleaving mid-write - it doesn't need
# to span back to the earlier read in load_resistance_catalogs(), since
# appending never overwrites rows another process already added.
update_sample_mutation_table = function(ids, sample_mut_compare, sample_mut_file) {
  io_with_lock(sample_mut_file, function() {
    for (id in ids)
      io_write_tsv(sample_mut_compare[[id]]$new_mut,
                   filename = sample_mut_file, col.names = FALSE, append = TRUE)
  })
}

# 16. Writing the report to a directory with results for all samples so
# far. Unlike the catalogs above, each write here is only ever this run's
# own freshly-computed result for one sample - it never merges in a shared
# read, so there's no lost-update risk. The only remaining race is the same
# sample ID being written by two runs at once (already an edge case
# get_pending_resistance_samples() mostly avoids); locking per target file
# (rather than one lock for the whole all_res_dir) catches that without
# serializing writes for different sample IDs against each other.
write_master_resistance_reports = function(ids, resistance, all_res_dir,
                                           config, druglist, pipeline_dir) {
  for (id in ids) {
    f = file.path(all_res_dir,
                    sub("ID", id, config$filenames$resistance))
    io_with_lock(f, function() {
      io_write_res_report(resistance = resistance[[id]],
                          resistancefile = f,
                          samplename = id,
                          druglist = druglist,
                          res_catalog = config$resistance$res_catalog,
                          pipeline_dir = pipeline_dir)
      io_write_res_table(resistance = resistance[[id]],
                         tablefile = file.path(all_res_dir, sub("ID", id, config$filenames$resistance_table)),
                         samplename = id,
                         druglist = druglist,
                         res_catalog = config$resistance$res_catalog,
                         pipeline_dir = pipeline_dir)
    })
  }
}
