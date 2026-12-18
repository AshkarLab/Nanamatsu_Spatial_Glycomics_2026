library(dplyr); library(readr)

samples <- sort(unique(all_merged_filtered$sample))

for (s in samples) {
  sample_df <- all_merged_filtered %>%
    filter(sample == s)
  write_csv(sample_df, file.path(out_path, paste0("samples_merged_coordinates_intensities_filtered_", s, ".csv")))
  
  cat("Sample:", s, "\n")
  cat("Spots:", nrow(sample_df), "\n\n")}
cat("Finished splitting", length(samples), "samples.\n")
cat("Samples:", paste(samples, collapse = ", "), "\n")

