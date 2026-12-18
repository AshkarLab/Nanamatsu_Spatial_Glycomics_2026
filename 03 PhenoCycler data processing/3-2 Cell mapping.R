library(dplyr); library(ggplot2); library(ragg)
md <- scaled.subset
sample_id <- "0873-8"; max_dim <- 3800; point_size <- 1; legend_dot_size <- 5; dpi <- 300; flip_y <- TRUE
clusters <- paste0("L3_", 1:20)

base_colors <- c("#6A3D9A","#704FA3","#6664AD","#5878B5","#438EB5","#2FA5AC","#22B59A","#35BE78","#69C45D","#A2C94F","#D4C64A","#EFB447","#F39A3F","#ED7738","#DF5434","#A92F45")
soften_color <- function(x, amount = 0.15){m <- col2rgb(x); grDevices::rgb(m[1,] * (1 - amount) + 255 * amount, m[2,] * (1 - amount) + 255 * amount, m[3,] * (1 - amount) + 255 * amount, maxColorValue = 255)}
cluster_colors <- setNames(soften_color(grDevices::colorRampPalette(base_colors)(20), 0.15), clusters)

df_sample <- md %>% mutate(FastPG_L3 = as.character(FastPG_L3)) %>% filter(Sample == sample_id, !is.na(PosX), !is.na(PosY), FastPG_L3 %in% clusters)
if(!nrow(df_sample)) stop("No cells found for sample ", sample_id)

xmin <- min(df_sample$PosX); xmax <- max(df_sample$PosX); ymin <- min(df_sample$PosY); ymax <- max(df_sample$PosY)
width <- xmax - xmin; height <- ymax - ymin
if(width >= height){out_w <- max_dim; out_h <- as.integer(max_dim * height / width)} else {out_h <- max_dim; out_w <- as.integer(max_dim * width / height)}

p <- ggplot(df_sample, aes(PosX, PosY, color = FastPG_L3)) + geom_point(size = point_size, alpha = 0.9) + scale_color_manual(values = cluster_colors, limits = clusters, drop = FALSE) + coord_equal(expand = FALSE) + theme_void() + theme(legend.position = "right", legend.title = element_blank(), legend.text = element_text(size = 12), legend.key.height = grid::unit(0.7, "cm")) + guides(color = guide_legend(override.aes = list(size = legend_dot_size, alpha = 1)))

if(flip_y) p <- p + scale_y_reverse()

outpng <- file.path(out_path, paste0("centroid_sample-", sample_id, "_FastPG_L3_1-20.png"))
ragg::agg_png(outpng, width = out_w, height = out_h, units = "px", res = dpi)
print(p); dev.off()
