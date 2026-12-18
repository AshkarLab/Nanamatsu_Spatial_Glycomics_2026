library(dplyr); library(tidyr)

df <- data_with_umap
prop_long <- df %>%
  group_by(NE_cluster, FastPG_L3) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(NE_cluster) %>%
  mutate(total = sum(n), pct = 100 * n / total) %>%
  ungroup() %>%
  mutate(FastPG_L3 = factor(FastPG_L3, levels = unique(FastPG_L3[order(as.integer(sub(".*_", "", FastPG_L3)))]))) %>%
  arrange(NE_cluster, FastPG_L3)

prop_wide <- prop_long %>%
  select(NE_cluster, FastPG_L3, pct) %>%
  pivot_wider(names_from = FastPG_L3, values_from = pct, values_fill = 0)
write.csv(prop_wide, file = file.path(out_path, "cell_composition.csv"), row.names = FALSE)
