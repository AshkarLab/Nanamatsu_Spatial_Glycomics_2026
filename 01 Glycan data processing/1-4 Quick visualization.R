library(tidyverse)

target_glycan <- "Hex:7 HexNAc:2"

plot_df <- all_merged_filtered %>%
  filter(sample == "0873-8") %>%
  select(x, y, intensity = all_of(target_glycan))

q99 <- quantile(plot_df$intensity, 0.99, na.rm = TRUE)
ggplot(plot_df, aes(x, y, color = pmin(intensity, q99))) + geom_point(size = 0.4) + scale_y_reverse() + coord_fixed() +　 scale_color_viridis_c(na.value = "black") + theme_void() + labs(title = "0873-8 : Hex:7 HexNAc:2")
 
