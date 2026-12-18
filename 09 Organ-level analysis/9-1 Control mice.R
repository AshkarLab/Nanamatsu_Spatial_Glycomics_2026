library(data.table); library(dplyr); library(tidyr)
in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
glycan <- as.data.table(readRDS(file.path(in_path, "41G_glycan_within_kidneys.rds")))
sig_cols <- setdiff(names(glycan), c("sample","x","y","spot"))

res <- glycan[sample %in% c("0874-4","0875-6"), lapply(.SD, function(z) mean(as.numeric(z), na.rm = TRUE)), by = sample, .SDcols = sig_cols] %>%
  as_tibble() %>%
  pivot_longer(-sample, names_to = "signature", values_to = "mean_intensity") %>%
  pivot_wider(names_from = sample, values_from = mean_intensity) %>%
  mutate(mean_2samples = (`0874-4` + `0875-6`) / 2)

fwrite(as.data.table(res), file.path(out_path, "Control_glycan_signature.csv"))
