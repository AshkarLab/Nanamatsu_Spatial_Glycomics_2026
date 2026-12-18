library(data.table); library(dbscan)
in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
glycan <- as.data.table(readRDS(file.path(in_path, "glycan_6samples_percent_basic_branch_NeuAc_Fuc_NeuGc_BrNeuAc_BrFuc_BrNeuGc.rds")))
codex  <- as.data.table(readRDS(file.path(in_path, "41G_scaled_integrated_L3.rds")))

radius_px <- 19.614
samples <- intersect(unique(as.character(glycan$sample)), unique(as.character(codex$Sample)))

glycan_keep_list <- vector("list", length(samples))
count_long <- rbindlist(lapply(samples, function(s) {
  g <- glycan[sample == s & !is.na(x) & !is.na(y)]
  c <- codex[Sample == s & !is.na(PosX) & !is.na(PosY)]
  if (nrow(g) == 0 || nrow(c) == 0) { g[, n_codex := 0L]; return(data.table(sample = s, n_codex = integer(), n_glycan_pixels = integer())) }
  fr <- frNN(as.matrix(c[, .(PosX, PosY)]), query = as.matrix(g[, .(x, y)]), eps = radius_px)
  g[, n_codex := lengths(fr$id)]
  glycan_keep_list[[match(s, samples)]] <<- g[n_codex >= 1]
  tab <- as.data.table(table(g$n_codex))
  setnames(tab, c("n_codex", "n_glycan_pixels"))
  tab[, n_codex := as.integer(as.character(n_codex))]; tab[, sample := s]
  tab}), fill = TRUE)

glycan_keep <- rbindlist(glycan_keep_list, fill = TRUE)
saveRDS(glycan_keep, file.path(out_path, "41G_glycan_within_kidneys.rds"))

count_wide <- dcast(count_long, sample ~ n_codex, value.var = "n_glycan_pixels", fill = 0)
setnames(count_wide, old = setdiff(names(count_wide), "sample"), new = paste0("n_codex_", setdiff(names(count_wide), "sample")))
fwrite(count_wide, file.path(out_path, "glycan_pixels_codex_neighboring_cell_counts.csv"))
