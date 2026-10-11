#' Turn a pairwise distance matrix into cluster assignments
#'
#' Agglomerative single-linkage clustering: any two samples with a distance
#' `<= cutoff` are placed in the same cluster, and clusters transitively
#' merge whenever they share a sample. Clusters are numbered arbitrarily
#' (`"group_1"`, `"group_2"`, ...) in the order they're found; samples with
#' no pairwise distance at or below `cutoff` are simply absent from the
#' result (they don't get their own singleton group).
#'
#' @param mat A square, symmetric numeric distance matrix with sample IDs as
#'   both row and column names.
#' @param cutoff Maximum distance for two samples to be considered part of
#'   the same cluster.
#' @return A data.frame with columns `id` (sample ID) and `group` (cluster
#'   name), one row per clustered sample. Empty (0-row, correctly typed) if
#'   `mat` has no entries.
#' @noRd
matrix2cluster = function(mat, cutoff=0) {
  groups = data.frame(id = character(), group=character())
  if (length(mat) ==0) return(groups)
  i = 0
  wh =  which(mat <= cutoff, arr.ind = T)
  wh = wh[wh[, 1] < wh[, 2], , drop = F]
  wh = cbind(rownames(mat)[wh[, 1]], rownames(mat)[wh[, 2]])
  while (nrow(wh) >0) {
    i = i+1
    group = wh[1, ]
    grouprows = 1
    x = which(wh[, 1] %in% group | wh[, 2] %in% group)
    while (length(grouprows) < length(x)) {
      grouprows = x
      group = as.character(wh[grouprows,])
      x = which(wh[, 1] %in% group | wh[, 2] %in% group)
    }
    group = sort(unique(group))
    groups = rbind(groups, data.frame(id=group, group = paste("group", i, sep = "_")))
    wh = wh[which(!(wh[, 1] %in% group | wh[, 2] %in% group)), , drop = F]
  }
  return(groups)
}

#' Keep one representative sample per 0-SNP-identical group
#'
#' Given a set of sample IDs and their known groupings (typically the
#' 0-SNP-identical clusters found in a previous run), drops every member of
#' each group except one, so downstream pairwise comparison only has to
#' handle one "stand-in" per cluster instead of every redundant sample.
#' Within each group, the representative kept is the one that sorts first
#' by ID (not chosen at random), so the same representative is picked every
#' time this is run on the same data.
#'
#' @param ids Either a character vector of sample IDs, or a data.frame
#'   containing an `id` column (in which case the whole data.frame is
#'   filtered down to the kept rows and returned).
#' @param group A data.frame with columns `id` and `group`, giving the
#'   known grouping to deduplicate by.
#' @return The de-duplicated version of `ids` (same type as the input: a
#'   character vector, or a filtered data.frame).
#' @noRd
remove_redundancy = function(ids, group) {
  if (inherits(ids, "data.frame") & "id" %in% names(ids)) {
    id = remove_redundancy(ids$id, group = group)
    return(ids[ids$id %in% id,])  
  }
  if (sum(ids %in% group$id) <= 1) return(ids)
  group = group[group$id %in% ids,]
  # Sorted by id, not shuffled - which sample "stands in" as the
  # representative for a 0-SNP-identical cluster no longer varies from one
  # run to the next (any choice is equally valid; a deterministic one is
  # reproducible and easier to debug).
  group = group[order(group$id), ]
  remove_id = tapply(group$id, group$group, function(x) x[-1])
  ids = setdiff(ids, unlist(remove_id))
  return(ids)
}

#' Get a pairwise distance matrix for each potential cluster in a draft level
#'
#' For every candidate group in `pgroup`, runs MTBseq comparative analysis
#' (via [get_dist_matrix()]) on just that group's samples and collects the
#' resulting pairwise SNP-distance matrix. A random 3-letter stamp is used
#' in the temporary project name for this run so that files from concurrent
#' runs (or from a previous call) don't collide. Once every matrix's row
#' names have been verified to match the samples that were supposed to be
#' in that group, the intermediate comparative-analysis files created for
#' this run are cleaned up (the final matrices are kept in memory, in the
#' returned list, not re-read from disk by the caller).
#'
#' @param pgroup A data.frame with columns `id` (sample ID) and `group`
#'   (candidate cluster name) - the potential clusters to compute distance
#'   matrices for.
#' @param sample_id A data.frame with columns `id` and `lib`, giving the
#'   library number for every sample referenced in `pgroup`.
#' @param draftdir Path to the draft-level directory to run the comparison
#'   in.
#' @param ref Name of the reference genome to pass to MTBseq.
#' @param window If more than one variant occurs within this window in the
#'   same sample, those positions are excluded from the comparison.
#' @param maxdist SNP-distance cutoff passed through to MTBseq's TBjoin
#'   step.
#' @param output_steps A data.frame listing the directories/file-name
#'   patterns of comparative-analysis output files, so stale files from a
#'   previous run under the same project name can be removed first (see
#'   [run_comparative_analysis()]).
#' @param n_cores Number of cores to use for the comparison.
#' @param project_dir The pipeline's working project directory, to return
#'   to after the comparison (which temporarily changes the working
#'   directory to `draftdir`).
#' @return A named list of distance matrices, one per group in `pgroup`,
#'   named by the group's name.
#' @noRd
pgroup_2_matrices =  function(pgroup,
                              sample_id,
                              draftdir,
                              ref,
                              window = 0,
                              maxdist = 12,
                              output_steps = NULL,
                              n_cores = 1, 
                              project_dir) {

  # Creating a three letter stamp, to distinguish the files created in this
  # specific run
  stamp = paste(sample(LETTERS, 3, replace = T), collapse = "")

  # for each potential cluster, getting a pairwise distance matrix
  groupnames = unique(pgroup$group)
  matlist = lapply(groupnames, function(g) {
    id = pgroup$id[pgroup$group == g]
    logger::log_info("Comparing ", length(id), " samples: ", paste(id, collapse = ", "))
    
    get_dist_matrix(sample_id = sample_id[sample_id$id %in% id, ],
                    ref = ref,
                    draftdir = draftdir,
                    project_name = gsub("group", stamp, g),
                    window = window,
                    maxdist = maxdist,
                    output_steps = output_steps,
                    n_cores = n_cores,
                    project_dir = project_dir)
  })
  names(matlist) = groupnames
  if (all(sapply(groupnames, function(g)
    setequal(pgroup$id[pgroup$group == g], rownames(matlist[[g]]))))) {
    io_remove_temp_ca_files(draftdir, stamp)
  } else
    log_abort(step_name = "Find clusters", 
              msg = paste("Results files do not match potential groups (pgroup) for", stamp))
  return(matlist)

}

#' Filter samples down to those with the required files in a draft directory
#'
#' For each input file type listed in `input_steps`, checks whether exactly
#' one matching file exists for every sample (identified by `<id>_<lib>`)
#' in `draftdir`. A sample missing a file, or matching more than one file,
#' for any required input type is dropped from the result (with a warning
#' logged either way, so a silently-dropped sample is never invisible).
#'
#' @param sample_id A data.frame with columns `id` and `lib`.
#' @param draftdir Path to the draft-level directory to check.
#' @param input_steps A data.frame of required input file types, with
#'   columns `dir` (subdirectory under `draftdir`) and `file_pattern` (a
#'   pattern containing `<sampleid>` and/or `<lib>` placeholders, which are
#'   replaced with wildcards here).
#' @return `sample_id`, filtered down to the rows with exactly one matching
#'   file for every required input type.
#' @noRd
sampleid_in_draftdir = function(sample_id,
                                draftdir,
                                input_steps) {

  input_steps$file_pattern <- input_steps$file_pattern |>
    stringr::str_replace("<sampleid>", ".*") |>
    stringr::str_replace("<lib>", ".*")

  for (i in seq_len(nrow(input_steps))) {
    d  = file.path(draftdir, input_steps$dir[i])
    idlib = paste(sample_id$id, sample_id$lib, sep = "_")
    file_list = io_find_preexist(dir = d,
                                 sampleids = idlib,
                                 filename_pattern = input_steps$file_pattern[i], 
                                 step_name = "Find clusters")
    if (!identical(idlib, names(file_list)))
      # stop(paste("Unexpected value when looking for files in", d))
      log_abort(step_name = "Find clusters", 
                msg = paste("Unexpected value when looking for files in", d))
    n_files = sapply(file_list, length)
    # Both a missing sample (0 files) and an ambiguously-matched one (>1
    # files) get silently dropped below - warn about both, for any count
    # (not just 2+), so even a single missing/ambiguous sample isn't
    # dropped with zero indication anything happened.
    if (any(n_files == 0)) {
      missing_ids = idlib[n_files == 0]
      logger::log_warn(paste(c(
        paste0("These samples do not have all the needed files in ", d, ":"),
        missing_ids), collapse = "\n"))
    }
    if (any(n_files > 1)) {
      ambiguous_ids = idlib[n_files > 1]
      logger::log_warn(paste(c(
        paste0("These samples matched more than one file in ", d, ":"),
        ambiguous_ids), collapse = "\n"))
    }
    sample_id  = sample_id[n_files == 1, ]
  }
  return(sample_id)
}


#' Run comparative analysis for a group of samples and read the resulting distance matrix
#'
#' Temporarily changes the working directory to `draftdir`, runs MTBseq
#' comparative analysis on `sample_id` via [run_comparative_analysis()],
#' then locates and reads back the pairwise SNP-distance matrix file that
#' run produced. Aborts (saving the environment to `tmp.RData` for
#' debugging) if the expected matrix file can't be found unambiguously, or
#' if its sample names don't match the requested group.
#'
#' @param sample_id A data.frame with columns `id` and `lib` for the
#'   samples to compare.
#' @param draftdir Path to the draft-level directory to run the comparison
#'   in.
#' @param ref Name of the reference genome to pass to MTBseq.
#' @param project_name MTBseq project name to use for this run; also used
#'   to locate the resulting matrix file afterward.
#' @param window If more than one variant occurs within this window in the
#'   same sample, those positions are excluded from the comparison.
#' @param maxdist SNP-distance cutoff passed through to MTBseq's TBjoin
#'   step.
#' @param output_steps A data.frame listing directories/file-name patterns
#'   of comparative-analysis output files, passed through to
#'   [run_comparative_analysis()] for cleaning up stale files.
#' @param n_cores Number of cores to use for the comparison.
#' @param project_dir The pipeline's working project directory, to return
#'   to on exit.
#' @return The pairwise SNP-distance matrix (samples x samples) produced by
#'   this comparison.
#' @noRd
get_dist_matrix = function(sample_id,
                           draftdir,
                           ref = NULL,
                           project_name="temp",
                           window=0,
                           maxdist = 12,
                           output_steps = NULL,
                           n_cores = 1, 
                           project_dir) {
  # logger::log_info("\ncompare ", nrow(sample_id), " samples\n", "")

  on.exit(setwd(project_dir))
  setwd(draftdir)

  # Running comparative analysis
  tbjointcmd = run_comparative_analysis(sample_id,
                                        draftdir,
                                        ref = ref,
                                        project_name=project_name,
                                        window=window,
                                        maxdist = maxdist,
                                        output_steps = output_steps,
                                        n_cores = n_cores, 
                                        project_dir
  )
  # Getting the pairwise distance matrix found from the comparative analysis
  p = paste0(project_name, "_joint_cf4_cr4_fr75_ph4_samples", nrow(sample_id),
             "_amended_u95_phylo_w", window, ".matrix")
  if (is.na(window)) p = gsub("amended_u95_phylo_wNA", "amended_u95_phylo_w.*", p)
  distmatfile = list.files(paste0(draftdir, "/Groups"), pattern = p, full.names = T)
  if (length(distmatfile) == 1) {
    distmat = io_read_distmatrix(distmatfile)
    if (setequal(colnames(distmat), sample_id$id))
      return(distmat) else {
        save(list =ls(), file = file.path(project_dir, "tmp.RData"))
        stop("\nrownames of ", distmatfile, 
             " do not match the samples in the potential group.",
             "\nsaving environment to ", project_dir, "/tmp.RData\n", sep="")
      }
  } else {
    save(list =ls(), file = "tmp.RData")
    stop("\nCould not find matrix file by the name ", p, " in ", draftdir, 
         "/Groups .\nsaving environment to ",project_dir, "/tmp.RData\n", sep = "" )
  }
}

#' Write a sample-ID file and run MTBseq's TBjoin comparative-analysis step
#'
#' Writes `sample_id` out as the MTBseq sample-ID file for `project_name`,
#' removes any stale output files left over from a previous run under the
#' same project name and sample count (except files already under a
#' `Groups` subdirectory, which are kept since they're lightweight and may
#' still be useful), then invokes MTBseq's TBjoin step on this project.
#' Assumes the working directory is already `draftdir` (set by the caller).
#'
#' @param sample_id A data.frame with columns `id` and `lib` for the
#'   samples to compare.
#' @param draftdir Path to the draft-level directory the comparison runs
#'   in.
#' @param ref Name of the reference genome to pass to MTBseq.
#' @param project_name MTBseq project name for this run.
#' @param window If more than one variant occurs within this window in the
#'   same sample, those positions are excluded from the comparison.
#' @param output_steps A data.frame of output file types (with `dir` and
#'   `file_pattern`, the latter containing `<project>`/`<nsamples>`
#'   placeholders) whose stale prior-run files should be removed before
#'   this run. If not a list with a `file_pattern` element, no cleanup is
#'   performed.
#' @param maxdist SNP-distance cutoff passed through to MTBseq's TBjoin
#'   step.
#' @param n_cores Number of cores to use for the comparison.
#' @param project_dir The pipeline's working project directory, to return
#'   to on exit.
#' @return The value returned by [io_run_mtbseq()] for this TBjoin run.
#' @noRd
run_comparative_analysis = function(sample_id,
                                    draftdir,
                                    ref = NULL,
                                    project_name="temp",
                                    window=0,
                                    output_steps = NULL,
                                    maxdist = 12,
                                    n_cores = 1, 
                                    project_dir) {
  on.exit(setwd(project_dir))
  setwd(draftdir)

  sampleidfile = paste(project_name, "_sampleid", sep="")
  io_write_tsv(df = sample_id,
               filename = sampleidfile,
               append = FALSE,
               col.names = FALSE)
  if (is.list(output_steps) & "file_pattern" %in% names(output_steps)) {
    # Removing files under the same project name with the same number of samples
    output_steps$file_pattern <- output_steps$file_pattern |>
      stringr::str_replace("<project>", project_name) |>
      stringr::str_replace("<nsamples>", as.character(nrow(sample_id)))
    x = lapply(seq_len(nrow(output_steps)), function(i) {
      io_list_input_files(output_steps$dir[i],
                          patterns = output_steps$file_pattern[i], 
                          step_name = "Find clusters")
    })
    # Keeping files in "Groups" directory, as they are not heavy and may be usefull
    # in the future
    x = unlist(x)
    x = x[basename(dirname(x)) != "Groups"]
    io_file_remove(x)
  }

  # Running MTBseq comparative analysis:
  tbjointcmd = io_run_mtbseq(sampleidfile = sampleidfile,
                             TBstep = "TBjoin",
                             ref = ref,
                             window = window,
                             distance = maxdist,
                             project_name = project_name,
                             n_cores = n_cores)
  # invisible(NULL)
  return(tbjointcmd)
}

#' Append an "ungrouped" row for every new sample that ended up in no group
#'
#' `data.frame(id = <no ids>, group = "ungrouped")` is an error in R
#' ("arguments imply differing number of rows: 0, 1") because the length-1
#' `group` can't be recycled against a zero-length `id`. That used to abort
#' cluster detection exactly when every new sample had clustered with
#' others - found in a real single-sample run (Oxfordshire_2014, ERR400306),
#' which clustered with older samples and so left nothing ungrouped. It
#' only ever worked when at least one new sample happened to be ungrouped.
#'
#' @param group This run's id/group table (grouped samples only).
#' @param new_ids Character vector of all the run's new sample ids.
#' @return `group` with one `"ungrouped"` row appended per id in `new_ids`
#'   that isn't in `group$id`; unchanged if there are none.
#' @noRd
add_ungrouped_ids = function(group, new_ids) {
  ids = setdiff(new_ids, group$id)
  ungrouped = data.frame(id = ids, group = rep("ungrouped", length(ids)),
                         stringsAsFactors = FALSE)
  rbind(group, ungrouped)
}

#' Relabel one run's id/group table with the master table's cluster names
#'
#' Cluster detection numbers a run's clusters from `group_1` on, independent
#' of the master all-runs table, so the same cluster was called one thing in
#' the run's own `Clusters/groups.tab` (which the sample reports read) and
#' another in the master (e.g. a run's `group_1` was the master's `group_4`
#' - found in real Oxfordshire_2014 data, where this differed for almost
#' every run). The master keeps its names stable as it grows
#' ([merge_groups()] only ever adds new numbers or folds into the existing
#' lowest one), so the run's table is relabelled from it. Only the names
#' change - the run's membership stays as it is.
#'
#' @param group This run's id/group table, including its `"ungrouped"`
#'   rows.
#' @param master The master table after this run was folded into it (see
#'   [merge_cluster_tables()]). Every id in `group` is in it by
#'   construction.
#' @return `group` with each id's group name taken from `master`: grouped
#'   rows sorted by group number, then ungrouped rows.
#' @noRd
use_master_group_names = function(group, master) {
  group$group = master$group[match(group$id, master$id)]
  rbind(sort_group(group[group$group != "ungrouped", ]),
        group[group$group == "ungrouped", ])
}

#' Fold one run's id/group table into the master all-runs cluster table
#'
#' Grouped rows from both tables are merged via [merge_groups()]. Ungrouped
#' rows (`group == "ungrouped"`) from both are unioned - but only for ids
#' that don't end up in any group. A sample that was ungrouped in an earlier
#' run can join a group in a later one (a new sample turns out to be close
#' to it); its stale "ungrouped" row must go then, otherwise the master
#' table lists it twice, once grouped and once ungrouped (found in real
#' data, 2026-10-08: 9 samples of a 251-row table, each ungrouped until a
#' later batch put it in a group).
#'
#' @param cluster_all The master id/group table so far (may be 0-row).
#' @param group This run's id/group table, including its `"ungrouped"`
#'   rows.
#' @return A data.frame with columns `id` and `group`: grouped rows first,
#'   then ungrouped rows, every id appearing exactly once.
#' @noRd
merge_cluster_tables = function(cluster_all, group) {
  all_grouped = merge_groups(list(cluster_all[cluster_all$group != "ungrouped", ],
                                  group[group$group != "ungrouped", ]))
  all_ungrouped = merge(cluster_all[cluster_all$group == "ungrouped", ],
                        group[group$group == "ungrouped", ], all = TRUE)
  all_ungrouped = all_ungrouped[!all_ungrouped$id %in% all_grouped$id, ]
  rbind(all_grouped, all_ungrouped)
}

#' Merge multiple id/group tables into one, renumbering and unioning as needed
#'
#' Combines a list of `id`/`group` data.frames (each using its own
#' independent `"group_N"` naming) into a single data.frame with a
#' consistent, non-colliding set of group names. The first data.frame in
#' the list is used as the starting point; each subsequent data.frame's
#' groups are then folded in one at a time. If a group in a later
#' data.frame shares any sample with an existing group in the merged
#' result, the two are unioned (kept under the earliest/lowest-numbered
#' group name); otherwise the group is added under a fresh, higher group
#' number.
#'
#' @param pgroups A list of data.frames, each with columns `id` and
#'   `group`. Empty/degenerate data.frames (fewer than 2 columns or 0 rows)
#'   are ignored.
#' @return A single data.frame with columns `id` and `group`, sorted by
#'   group number (see [sort_group()]). Empty (0-row, correctly typed) if
#'   `pgroups` is empty or contains no usable data.frames.
#' @noRd
merge_groups = function(pgroups = list()) {
  empty_group = data.frame(id=character(), group = character(), stringsAsFactors = F)
  if (length(pgroups) == 0) return(empty_group)
  pgroups = pgroups[sapply(pgroups, function(x)
    length(x) >=2 && nrow(x) >0)]
  if (length(pgroups) == 0)
    return(empty_group)

  # The first data.frame in the list will be the base for buliding one master
  # data.frame
  pgroup = pgroups[[1]]
  if (length(pgroups) <=1) return(pgroup)

  # Getting the highest group number. new groups will have numbers higher than
  # it.
  groupindex = as.numeric(gsub("group_", "", unique(pgroup$group)))
  m = max(c(0, groupindex))

  # Going over the data.frames of groups and comparing them to the master data.frame
  for (i in 2:length(pgroups)) {
    group = pgroups[[i]]
    # For each new data.frame, going over its groups
    for (g in unique(group$group)) {
      gid = group$id[group$group == g]
      # If some of the samples in the new group are included in the master already,
      # the samples that appear in the in this group with them will be added
      # to their master clusters:
      if (sum(gid %in% pgroup$id) >0) {
        prevg = pgroup$group[pgroup$id %in% gid]
        prevg1 = prevg[which.min(as.numeric(gsub("group_", "", prevg)))]
        pgroup$group[pgroup$group %in% prevg] <- prevg1
        gid = setdiff(gid, pgroup$id)
        if (length(gid) >0) {
          x = data.frame(id = gid, group = rep(prevg1, length(gid)), stringsAsFactors = F)
          pgroup = rbind(pgroup, x)
        }
      # If none of the samples in the new group appear in the master data.frame,
      # this group will be added to the master data.frame with a new group name.
      } else {
        m = m+1
        x = data.frame(id = gid, group = rep(paste("group_", m, sep = ""), length(gid)),
                       stringsAsFactors = F)
        pgroup = rbind(pgroup, x)
      }
    }
  }
  pgroup = sort_group(pgroup)
  return(pgroup)
}

#' Sort an id/group table by group number
#'
#' @param group A data.frame with a `group` column of the form
#'   `"group_<n>"`.
#' @return `group`, row-ordered by the numeric part of `group$group`.
#' @noRd
sort_group = function(group) {
  n = as.numeric(sub("group_", "", group$group))
  return(group[order(n), ])
}

#' Drop groups that contain none of the new samples
#'
#' @param group A data.frame with columns `id` and `group`.
#' @param sample_id_new A data.frame (or anything with an `id` column) of
#'   the newly-added samples of interest.
#' @return `group`, filtered down to rows belonging to a group that
#'   contains at least one sample from `sample_id_new`.
#' @noRd
group_only_new = function(group, sample_id_new) {
  sample_id_new_group = tapply(group$id, group$group, function(id)
    any(id %in% sample_id_new$id))
  group = group[group$group %in% names(which(sample_id_new_group)), ]
  return(group)
}


#' Split a group of 0-SNP-identical samples by matching ambiguous/uncovered loci
#'
#' Two samples can appear 0-SNP-distant from each other while still
#' differing in which positions are ambiguous or uncovered - those
#' positions simply weren't compared. This splits a single candidate group
#' (already known to be 0-SNP-identical at the compared positions) into
#' finer sub-groups so that only samples with an *exactly* matching set of
#' ambiguous positions and an exactly matching set of uncovered positions
#' end up considered truly interchangeable. Samples are only considered
#' interchangeable if they match on BOTH the ambiguous-loci set and the
#' uncovered-loci set, since MTBseq treats zero coverage and
#' low-confidence-but-covered positions differently: zero coverage always
#' excludes a position from the whole batch's phylo table, while an
#' ambiguous covered position only dilutes the `--unambig` percentage.
#' Samples missing from `badpos` altogether (no bad-loci information) are
#' given a unique fake bad-loci string so they never match any other
#' sample.
#'
#' @param pgroup A data.frame with columns `id` and `group`, all rows
#'   belonging to a single candidate 0-SNP group.
#' @param badpos A data.frame with columns `id`, `ambig_pos`, and
#'   `unc_pos` (ambiguous and uncovered positions, as strings) for each
#'   sample.
#' @return A data.frame with columns `id` and `group`, the input group
#'   split (and re-merged/renumbered via [merge_groups()]) into
#'   sub-clusters of samples with identical bad-loci sets.
#' @noRd
filter_by_good_loci = function(pgroup, badpos) {
  # Samples are only considered interchangeable if they match on BOTH the
  # ambiguous-loci set and the uncovered-loci set, since MTBseq treats zero
  # coverage and low-confidence-but-covered positions differently (zero
  # coverage always excludes a position from the whole batch's phylo table,
  # while an ambiguous covered position only dilutes the --unambig percentage).
  ids_bad_loci = paste(badpos$ambig_pos, badpos$unc_pos, sep = "|")
  names(ids_bad_loci) = badpos$id
  
  # Adding fake bad loci to samples witn no information, such that they won't match any other samples
  missing_ids = setdiff(pgroup$id, badpos$id)
  x = lapply(seq_len(length(missing_ids)), function(i) -i)
  x = as.character(x)
  names(x) = missing_ids
  ids_bad_loci = c(ids_bad_loci, x)
  
  splitgroups = tapply(pgroup$id, pgroup$group, function(ids){
    idslist = split_group_by_bad_loci(ids_bad_loci[ids])
    lapply(idslist, function(x) pgroup[pgroup$id %in% x,])
  })
  # splitgroups = unlist(splitgroups, recursive = F)
  splitgroups[sapply(splitgroups, class) == "list"] = 
    lapply(splitgroups[sapply(splitgroups, class) == "list"] , merge_groups)
  splitgroups = merge_groups(splitgroups)
  return(splitgroups)
}

#' Apply [filter_by_good_loci()] across a list of candidate groups
#'
#' @param groups A list of candidate group data.frames (as produced by
#'   [matrix2cluster()], e.g. one per draft-level cluster). Non-data.frame
#'   elements and single-row data.frames are ignored (nothing to split).
#' @param badpos A data.frame with columns `id`, `ambig_pos`, and
#'   `unc_pos`, passed through to [filter_by_good_loci()].
#' @return A single merged data.frame with columns `id` and `group` (see
#'   [merge_groups()]), combining every group's finer sub-clusters.
#' @noRd
groups_by_good_loci = function(groups, badpos) {
  groups = groups[sapply(groups, class) == "data.frame"]
  groups = groups[sapply(groups, nrow) >1]
  splitgroups = lapply(groups, function(pgroup) {
    filter_by_good_loci(pgroup, badpos) 
  })
  splitgroups = merge_groups(splitgroups)
  return(splitgroups)
}

#' Re-attach samples dropped from comparison back into the new potential groups
#'
#' A sample can go missing partway through clustering (e.g. it lacked the
#' files needed for comparison at this draft level - see
#' [sampleid_in_draftdir()]). This puts each such sample back into the
#' new-level potential groups, attached to whichever new-level group(s) its
#' former group-mates (from `old_pgroup`, restricted to `new_ids`) ended up
#' in - so it isn't silently dropped from being screened at coarser draft
#' levels just because it was momentarily uncomparable.
#'
#' @param missing_ids Character vector of sample IDs that dropped out of
#'   comparison at this draft level.
#' @param new_ids Character vector of sample IDs that were actually
#'   compared and have groups in `new_pgroup`.
#' @param old_pgroup A data.frame with columns `id` and `group`: the
#'   potential groups before this draft level's comparison (still contains
#'   `missing_ids`).
#' @param new_pgroup A data.frame with columns `id` and `group`: the
#'   potential groups resulting from this draft level's comparison (does
#'   not contain `missing_ids`).
#' @return `new_pgroup` with rows added for each sample in `missing_ids`,
#'   attached to the new group(s) corresponding to its old group-mates.
#' @noRd
add_missing_ids = function(missing_ids, new_ids, old_pgroup, new_pgroup) {
  if (length(missing_ids) > 0) {
    for (g in unique(old_pgroup$group[old_pgroup$id %in% missing_ids])) {
      a = missing_ids[old_pgroup$group[old_pgroup$id %in% missing_ids] == g]
      b = old_pgroup$id[old_pgroup$id %in% new_ids & old_pgroup$group == g]
      new_g = unique(new_pgroup$group[new_pgroup$id %in% b])
      x = data.frame(id = rep(a, length(new_g)), group = rep(new_g, each = length(a)))
      new_pgroup = rbind(new_pgroup, x)
    }
  }
  return(new_pgroup)
}

