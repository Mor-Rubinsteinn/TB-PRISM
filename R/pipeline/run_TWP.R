pipeline_dir = normalizePath("/data/home/mor/TB-PRISM")

f = list.files(file.path(pipeline_dir, "R", "core"), full.names = T)
f = f[grep("helper", f, invert = T)]
f = f[grep("old", f, invert = T)]
for (x in f) source(x)
f = list.files(file.path(pipeline_dir, "R", "core", "helper_functions"), full.names = T)
f = f[grep("old", f, invert = T)]
for (x in f) source(x)
f = list.files(file.path(pipeline_dir, "R", "io"), pattern = "^io", full.names = T)
f = f[grep("old", f, invert = T)]
for (x in f) source(x)
f = list.files(file.path(pipeline_dir, "R", "steps"), pattern = "^step", full.names = T)
f = f[grep("old", f, invert = T)]
for (x in f) source(x)


configdir = normalizePath(file.path(pipeline_dir, "dependencies"))
configfiles = list.files(configdir, pattern = "yml$", full.names = T)
config = lapply(configfiles, function(f) yaml::read_yaml(f))
names(config) = sub(".yml", '', basename(configfiles))

# ca_dir_file = read.delim(
#   normalizePath(file.path(configdir, "ca_directories_and_files.tsv")))

input_files = scan("input_files.txt", what = "", quiet = T)

step_new_seqrun(input_files, config)
step_fastqc(config)
step_quality_trim(config)
step_read_taxonomy(config)

mtbseq_steps = io_read_table(file = normalizePath(
  file.path(configdir, "MTBseq_steps.tsv")))
step_MTBseq(config,
            mtbseq_steps = mtbseq_steps,
            run_ca = FALSE)
snakemakefile = normalizePath(file.path(pipeline_dir, "snakefiles", "Snakefile"))
# step_resistance(config, snakemakefile)

draft_table = read.delim(normalizePath(file.path(configdir, "draft_table.tsv")))

step_add_2_comparative_analysis(config)
step_find_clusters(config = config,
                   draft_table = draft_table,
                   mtbseq_steps = mtbseq_steps)
step_write_reports(config,
                   reference = ,
                   pipeline_dir = pipeline_dir)
step_delete_temp_dirs(config)
