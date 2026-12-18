library(tidyverse)

in_path  <- "C:/Users/ananamat/Desktop/N-glycomics/Registration/pixel_glycan"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/Registration"
dir.create(out_path, recursive = TRUE, showWarnings = FALSE)

norm_spot <- function(x) {
  x <- as.character(x)
  x <- stringr::str_trim(x)
  x <- stringr::str_remove(x, "^Spot\\s*")
  x <- gsub("[[:space:]]", "", x)
  num <- suppressWarnings(as.numeric(x))
  ifelse(is.na(num), x, format(num, scientific = FALSE, trim = TRUE))}

coord_files <- list.files(in_path, pattern = "_pixel_coordinates\\.csv$", full.names = TRUE)
inten_files <- list.files(in_path, pattern = "_pixel_intensities\\.csv$", full.names = TRUE)

coord_samples <- sub("_pixel_coordinates\\.csv$", "", basename(coord_files))
inten_samples <- sub("_pixel_intensities\\.csv$", "", basename(inten_files))
samples <- intersect(coord_samples, inten_samples)

cat("Matched samples:", length(samples), "\n")

merged_list <- purrr::map(samples, function(s) {
  coord_file <- coord_files[coord_samples == s][1]
  inten_file <- inten_files[inten_samples == s][1]
  
  coords <- read_csv(coord_file, show_col_types = FALSE) %>%
    rename(spot_raw = 1) %>%
    mutate(spot = norm_spot(spot_raw))
  
  intens <- read_csv(inten_file, show_col_types = FALSE, name_repair = "minimal") %>%
    rename(spot_raw = 1) %>%
    mutate(spot = norm_spot(spot_raw)) %>%
    select(-spot_raw)
  
  merged <- left_join(coords, intens, by = "spot") %>%
    mutate(sample = s, .before = 1)
  
  write_csv(merged, file.path(out_path, paste0(s, "_merged_coordinates_intensities.csv")))
  merged})

all_merged <- bind_rows(merged_list)
write_csv(all_merged, file.path(out_path, "ALL_samples_merged_coordinates_intensities.csv"))
cat("All merged rows:", nrow(all_merged), "\n")
