
library(dplyr); library(ggplot2); library(ragg)
in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly/Neighbor/NE cluster WL L2"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly/Mapping WL 41G-36"
md <- readRDS(file.path(in_path, "41G_scaled_integrated_L3_WL_30um_NEclusters_L2.rds"))

max_dim <- 3800; point_size <- 1; legend_dot_size <- 5; dpi <- 300; flip_y <- TRUE
target_samples <- c("0873-9")
cluster_colors <- c("4"="#6A3D9A","6"="#704FA3","8"="#6664AD","0"="#5878B5","9"="#438EB5","1"="#2FA5AC","16"="#22B59A","17"="#35BE78","12"="#69C45D","3"="#75AD62","13"="#69C45D","18"="#B5B94C","2"="#EFB447","10"="#ED7738","11"="#DF5434","14"="#C83C3D","15"="#A92F45")
default_col <- "grey80"
dir.create(out_path, recursive = TRUE, showWarnings = FALSE)

for (sample_id in target_samples) {
  df_sample <- md %>% mutate(NE_cluster_chr = as.character(NE_cluster)) %>% filter(Sample == sample_id, !is.na(PosX), !is.na(PosY), !is.na(NE_cluster_chr))
  if (!nrow(df_sample)) { message("No cells found for sample ", sample_id); next }
  all_clusters <- unique(df_sample$NE_cluster_chr)
  other_clusters <- setdiff(all_clusters, names(cluster_colors))
  color_values <- c(cluster_colors, setNames(rep(default_col, length(other_clusters)), other_clusters))
  limits <- c(names(cluster_colors)[names(cluster_colors) %in% all_clusters], sort(other_clusters))
  breaks <- names(cluster_colors)[names(cluster_colors) %in% all_clusters]
  width <- diff(range(df_sample$PosX)); height <- diff(range(df_sample$PosY))
  if (width == 0) width <- 1
  if (height == 0) height <- 1
  if (width >= height) { out_w <- max_dim; out_h <- max(1, as.integer(max_dim * height / width)) } else { out_h <- max_dim; out_w <- max(1, as.integer(max_dim * width / height)) }
  p <- ggplot(df_sample, aes(PosX, PosY, color = NE_cluster_chr)) + geom_point(size = point_size, alpha = 0.9) + scale_color_manual(values = color_values, limits = limits, breaks = breaks, drop = FALSE) + coord_equal(expand = FALSE) + theme_void() + theme(legend.position = "right", legend.title = element_blank(), legend.text = element_text(size = 12), legend.key.height = grid::unit(0.7, "cm")) + guides(color = guide_legend(override.aes = list(size = legend_dot_size, alpha = 1))) + ggtitle(sample_id)
  if (flip_y) p <- p + scale_y_reverse()
  outpng <- file.path(out_path, paste0(sample_id, "_NE.png"))
  ragg::agg_png(outpng, width = out_w, height = out_h, units = "px", res = dpi)
  print(p)
  dev.off()}
