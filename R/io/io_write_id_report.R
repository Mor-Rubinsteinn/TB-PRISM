#' Write a single sample's human-readable identification report
#'
#' Writes a plain-text, section-by-section per-sample report: sample
#' information, sequencing information, analysis/pipeline-version
#' information, taxonomy, any flagged "concerns for further analysis"
#' (columns matching `/failed/i` in `metadata` that are non-empty), mapping
#' to the reference genome, drug resistance, and epidemiology/clustering -
#' each section falling back to `"Not done"`/`"Not found"` text where the
#' corresponding data is missing or empty. Written via
#' [io_write_with_backup()] (writing to a temp file first and keeping a
#' dated backup copy - see that function for why), so `filename` always ends
#' up holding the most recently generated report.
#'
#' @param metadata A single-row data frame of the sample's metadata (e.g.
#'   `metadata[i, ]` from the full pipeline metadata table); its `taxonomy_*`,
#'   `mapping_*`, `lineage*`, `seq_*`, and `*failed*` columns drive the
#'   corresponding report sections.
#' @param filename Path to write the report to.
#' @param general_info List with `pipeline_version`, `res_catalog`, and
#'   `reference` used in the Analysis Information and reference-genome
#'   sections.
#' @param resistance This sample's resistance result (the per-drug list
#'   produced by `get_resistance()`/[io_read_resistance()]), or an
#'   empty/zero-length value if resistance analysis wasn't run.
#' @param clusters Character vector of sample IDs in this sample's cluster
#'   (including itself), `NA` if clustering wasn't run, or empty if the
#'   sample wasn't assigned to any cluster.
#' @return The path of the file written (see [io_write_with_backup()]).
#' @noRd
io_write_id_report = function(metadata,
                              filename,
                              general_info,
                              resistance,
                              clusters
) {
  # Writing to a temp file and keeping a dated backup, via
  # io_write_with_backup() - see that function for why. The un-dated
  # `filename` always ends up holding the most recently generated report.
  write_fn = function(filename) {

    # Helper functions for writing the different report sections

    write_line = function(line, filename, append = TRUE) {
      write(x = line, file = filename, append = append)
    }

    write_section_headline = function(headline,
                                      filename,
                                      margins = TRUE,
                                      ...) {
      if (margins)
        headline  = paste("###" , headline, "###")
      write_line(line = headline, filename, ...)
    }

    write_df = function(df, filename) {
      io_write_tsv(df,
                   filename = filename,
                   append = TRUE,
                   col.names = FALSE)
    }

    write_blank_line = function(filename) {
      write_line(line = "", filename)
    }

    write_separator = function(filename) {
      write_line(line = "########################################",
                 filename)
      write_blank_line(filename)
    }

    # Writing sample information
    write_section_headline(headline = "Sample Information",
                           filename, append = FALSE)
    write_df(df = data.frame(title = "Sample name",
                             content = metadata$ID),
             filename)
    write_separator(filename)

    # Writing Sequencing information
    write_section_headline(headline = "Sequencing Information", filename)
    seqdata = metadata[grep("^seq", names(metadata))]
    names(seqdata) = sub("^seq_", "Sequencing ", names(seqdata))
    write_df(df = data.frame(title = names(seqdata),
                             content = unlist(seqdata)),
             filename)
    write_separator(filename)

    # Writing Analysis information
    write_section_headline(headline = "Analysis Information", filename)
    # write pipeline version
    write_df(df = data.frame(lapply(general_info$pipeline_version, "I")),
             filename)
    # Write version of resistance mutations catalog
    write_df(df = data.frame(title = "Resistance Mutation Catalog",
                             content = general_info$res_catalog),
             filename)
    # Write date of report
    write_df(df = data.frame(title = "Report created",
                             content = format(Sys.time(), "%d-%B-%Y %H:%M:%S %Z")),
             filename)
    write_separator(filename)

    # Writing Taxonomy information
    write_section_headline(headline = "Taxonomy", filename)
    taxdata = metadata[grep("taxonomy", names(metadata))]
    taxdata = taxdata[grep("[A-Za-z]", taxdata)]
    names(taxdata) = names(taxdata) |>
      stringr::str_remove(pattern = "taxonomy_") |>
      stringr::str_to_sentence()
    write_df(df = data.frame(title = names(taxdata),
                             content = unlist(taxdata)),
             filename)
    write_separator(filename)

    # Writing reasons for which the sample may have been excluded from further analysis.
    # Filtering to non-empty matches first (rather than checking length/
    # emptiness with && / ||) avoids a length>1 match - e.g. two different
    # metadata columns matching /failed/i - reaching a scalar-only operator.
    failed = grep("failed", names(metadata), ignore.case = T)
    failed = failed[nchar(metadata[failed]) > 0]
    if (length(failed) > 0) {
      write_section_headline(headline = "Concerns for further analysis", filename)
      for (i in failed)
        write_line(line = metadata[[i]], filename)
      write_separator(filename)
    }

    # Writing Mapping formation
    write_section_headline(headline = "Mapping to reference genome", filename)
    mapdata = metadata[grep("mapping", names(metadata))]
    if (all(nchar(mapdata) ==0)) {
      write_line("Not done", filename = filename)
    } else {
      names(mapdata) = names(mapdata) |>
        stringr::str_remove(pattern = "mapping_") |>
        stringr::str_to_sentence()
      mapdata = data.frame('Reference genome' = general_info$reference,
                           mapdata, check.names = F)
      write_df(df = data.frame(title = names(mapdata),
                               content = unlist(mapdata)),
               filename)
    }
    write_separator(filename)


    # Writing drug resistance formation
    write_section_headline(headline = "Antimycobacterial drug resistance", filename)
    if (length(resistance) ==0) {
      write_line("Not done", filename = filename)
    } else {
      suppressWarnings(
        io_write_tsv(df = resistance,
                     filename = filename,
                     append = TRUE))
    }
    write_separator(filename)

    # Writing epidemiology formation
    # Lineage:
    write_section_headline(headline = "Epidemiology", filename)
    lineage = metadata[grep("lineage", names(metadata))]
    # Collapsing to a plain vector first (rather than chaining length/
    # emptiness checks with ||) keeps this safe regardless of how many
    # columns match /lineage/ - any() and length()==0 always stay length 1.
    lineage_content = if (length(lineage) > 0) unlist(lineage) else character()
    if (length(lineage_content) == 0 || all(nchar(gsub(" ", "", lineage_content)) == 0)) {
      write_line("Not done", filename = filename)
      write_blank_line(filename)
    } else {
      names(lineage) = names(lineage) |>
        stringr::str_to_sentence()
      write_df(df = data.frame(title = names(lineage),
                               content = unlist(lineage)),
               filename)

      # Listing samples of the same cluster
      write_blank_line(filename)
      write_section_headline(headline = "Samples belonging to the same Cluster:",
                             filename, margins = FALSE)
      if (any(is.na(clusters))) {
        write_line("Not done", filename = filename)
      } else {
        if (length(clusters) > 0) {
          # Listing the sample's own ID first, then its cluster-mates. Only
          # reached when clusters is already non-empty (see the surrounding
          # if), so this can't turn a genuinely empty "Not found" case into
          # a false non-empty one.
          clusters = c(metadata$ID, setdiff(clusters, metadata$ID))
          write_df(df = data.frame(clusters), filename)
        } else {
          write_line("Not found", filename = filename)
        }
      }
    }
    write_separator(filename)

    write_section_headline(headline = "End of Report", filename)
  }

  io_write_with_backup(write_fn, filename)
}
