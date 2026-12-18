library(dplyr); library(tidyr)
markers <- c("IM", "IS", "OS", "CX")

total_tbl <- data_with_umap %>% 
  count(FastPG_L3, name = "Total")
timept_tbl <- data_with_umap %>%
  count(FastPG_L3, Sample) %>%
  pivot_wider(names_from = Sample, values_from = n, values_fill = 0)
marker_tbl <- data_with_umap %>%
  mutate(across(all_of(markers), ~ as.numeric(. > 0), .names = "pos_{col}")) %>%
  group_by(FastPG_L3) %>%
  summarise(across(starts_with("pos_"), sum), .groups = "drop") %>%
  rename_with(~ sub("^pos_", "", .x), starts_with("pos_"))

out_tbl <- total_tbl %>%
  left_join(timept_tbl, by = "FastPG_L3") %>%
  left_join(marker_tbl, by = "FastPG_L3")
write.csv(out_tbl, file.path(out_path, "cluster_summary.csv"), row.names = FALSE)
