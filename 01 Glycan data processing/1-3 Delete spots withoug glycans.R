hex_cols <- grep("^Hex", colnames(all_merged), value = TRUE)
cat("Hex columns found:", length(hex_cols), "\n")

all_merged_filtered <- all_merged %>%
  filter(rowSums(!is.na(select(., all_of(hex_cols)))) > 0)
cat("Removed spots:", nrow(all_merged) - nrow(all_merged_filtered), "\n")

write_csv(all_merged_filtered, file.path(out_path, "ALL_samples_merged_coordinates_intensities_filtered.csv"))
cat("Remaining spots:", nrow(all_merged_filtered), "\n")
