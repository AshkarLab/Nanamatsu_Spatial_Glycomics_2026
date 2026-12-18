library(tidyverse)

in_path  <- "C:/Users/ananamat/Desktop/N-glycomics/Registration/pixel_glycan"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/Registration"

dir.create(out_path, showWarnings = FALSE, recursive = TRUE)

files <- list.files(in_path, pattern = "_pixel_coordinates\\.csv$", full.names = TRUE)

coords <- purrr::map_dfr(files, \(f) {
  read_csv(f, show_col_types = FALSE) %>%
    mutate(sample = sub("_pixel_coordinates\\.csv$", "", basename(f)))})

write_csv(coords, file.path(out_path, "all_pixel_coordinates_merged.csv"))

p <- ggplot(coords, aes(x, y, color = sample)) + geom_point(size = 0.2) + coord_fixed() + theme_bw() + labs(title = "Merged pixel coordinates", x = "x", y = "y")
ggsave(file.path(out_path, "all_pixel_coordinates.png"), p, width = 10, height = 8, dpi = 300)
