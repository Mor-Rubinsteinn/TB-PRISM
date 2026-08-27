#  Getting a pairwise distance matrix and a minimum distance cutoff.
#  finding clusters with distances matching this cutoff.
#  Returning a data.frame of sample id and cluster it belongs to.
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

# Getting a list of sample IDs and a data.frame of groups. keeping only one
# sample from each group .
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

# A function for getting distance matrices for potential clusters in a draft level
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

# Checking if a certain sample has the files needed for running comparative 
# analysis in a the draft-level directory.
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


# A function for getting a group of samples and returning a pairwise distance matrix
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

# Getting a list of data.frames. Each data.frame has two columns, sample ids and
# the clusters/groups each sample belongs to. Merging all these data.frame into
# one. This includes new names because the same name is used for different
# clusters in different data.frame.
# If the same sample appears in more than one data.frame, all the clusters it
# belongs to will be merged to one big cluster.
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

# Getting a data.frame with two columns, sample ids and the clusters/groups
# each sample belongs to. sorting by group names.
sort_group = function(group) {
  n = as.numeric(sub("group_", "", group$group))
  return(group[order(n), ])
}

# Filtering out groups that have no member in 'sample_id_new'
group_only_new = function(group, sample_id_new) {
  sample_id_new_group = tapply(group$id, group$group, function(id)
    any(id %in% sample_id_new$id))
  group = group[group$group %in% names(which(sample_id_new_group)), ]
  return(group)
}


# Splitting a single group into sub-groups of samples with identical unambigious, covered, 
# loci which are not indels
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

# Splitting groups into sub-groups of samples with identical unambigious, covered, 
# loci which are not indels
groups_by_good_loci = function(groups, badpos) {
  groups = groups[sapply(groups, class) == "data.frame"]
  groups = groups[sapply(groups, nrow) >1]
  splitgroups = lapply(groups, function(pgroup) {
    filter_by_good_loci(pgroup, badpos) 
  })
  splitgroups = merge_groups(splitgroups)
  return(splitgroups)
}

# Getting a list of missing IDs, the list of new IDs to which we want to 
# find clusters, the old potential groups which contain both groups of IDs, 
# and the new potential groups where the missing IDs were not compared.
# Returning a potential groups data.frame based on the new groups, 
# but with the missing IDs added to the potential groups with the new IDs
# to which they were supposed to be compared.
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

