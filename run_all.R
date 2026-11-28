# Full pipeline: extraction, cohort, models, tables and figures.
# Usage:
#   Rscript run_all.R <mimic-iv-3.1 root> <eicu-crd-2.0 root> <output folder>

args <- commandArgs(TRUE)
if (length(args) != 3) stop("Usage: Rscript run_all.R <mimic_root> <eicu_root> <output_dir>")
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
for (f in sprintf("%02d", 1:9)) source(list.files(file.path(here, "R"), paste0("^", f, "_"), full.names = TRUE))

out <- normalizePath(args[3], mustWork = FALSE)
private <- file.path(out, "private")
results <- file.path(out, "results")
figures <- file.path(out, "figures")
dir.create(results, recursive = TRUE, showWarnings = FALSE)

extract_source("mimic", normalizePath(args[1]), private)
extract_source("eicu", normalizePath(args[2]), private)
run_analysis(private, results)
baseline_table(private, results)
decedent_table(private, results)
make_figures(results, figures)

doc <- officer::read_docx()
for (k in c("table1", "table2", "table3", "table4", "decedents")) {
  ft <- switch(k, table1 = table1_flex(results), table2 = table2_flex(results),
               table3 = table3_flex(results), table4 = table4_secondary_flex(results),
               decedents = decedent_flex(results))
  doc <- officer::body_add_par(doc, toupper(k))
  doc <- flextable::body_add_flextable(doc, ft)
}
print(doc, target = file.path(results, "tables.docx"))
writeLines(capture.output(sessionInfo()), file.path(results, "session_info.txt"))
message("Finished. Aggregate results: ", results)
