library(dbscan); library(data.table)

in_path  <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
data_scaled <- readRDS(file.path(in_path, "41G_scaled_integrated_L3.rds"))

compute_neighborhood_counts_by_sample <- function(data, radius, cluster_col = "FastPG_L3") {
  dt <- as.data.table(copy(data))
  stopifnot(all(c("Object","Sample","PosX","PosY", cluster_col) %in% colnames(dt)))
  dt[[cluster_col]] <- as.character(dt[[cluster_col]])
  clusters <- paste0("L3_", 1:20)
  res_all <- list()
  for (s in unique(dt$Sample)) {
    message("Processing Sample: ", s)
    sub <- dt[Sample == s]
    coords <- as.matrix(sub[, .(PosX, PosY)])
    fr <- frNN(coords, eps = radius)
    res <- lapply(seq_len(nrow(sub)), function(i) {
      idx <- fr$id[[i]]
      idx <- idx[idx != i]
      k <- length(idx)
      cnts <- if (k == 0) {
        setNames(integer(length(clusters)), paste0("cnt_", clusters))
      } else {
        tab <- table(factor(sub[[cluster_col]][idx], levels = clusters))
        setNames(as.integer(tab), paste0("cnt_", clusters))}
      c(list(Object = sub$Object[i], Sample = s, PosX = sub$PosX[i], PosY = sub$PosY[i], n_neighbors = k), cnts)})
    res_all[[s]] <- rbindlist(lapply(res, as.data.table), fill = TRUE)}
  rbindlist(res_all, fill = TRUE)}

radius_pixel <- 58.8
neighbor_counts <- compute_neighborhood_counts_by_sample(data = data_scaled, radius = radius_pixel)

cat("Cells with n_neighbors == 0:", sum(neighbor_counts$n_neighbors == 0), "\n")
neighbor_counts <- neighbor_counts[n_neighbors > 0]

data_scaled_updated <- merge(data_scaled, neighbor_counts, by = c("Object", "Sample", "PosX", "PosY"), all.x = FALSE, sort = FALSE)

cnt_cols <- paste0("cnt_L3_", 1:20)
set.seed(1)
eps <- 1e-6
for (col in cnt_cols) {
  x <- data_scaled_updated[[col]]
  x <- x + rnorm(length(x), sd = eps) 
  data_scaled_updated[[paste0(col, "_ave0")]] <- x - mean(x)}

out_rds_file <- file.path(in_path, "41G_scaled_integrated_L3_WL_30um.rds")
fwrite(data_scaled_updated, file.path(out_path, "neighbor_counts.csv"))
saveRDS(data_scaled_updated, out_rds_file)

