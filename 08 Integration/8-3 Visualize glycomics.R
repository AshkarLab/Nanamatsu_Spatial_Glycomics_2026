library(data.table); library(dplyr); library(ggplot2); library(viridis)
in_path <- "C:/Users/ananamat/Desktop/N-glycomics/Registration/bigwarp_prep_glycan"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
target_sample <- "0873-8"
target_glycan <- "Hex:7 HexNAc:2"

all_merged_filtered <- fread(file.path(in_path,"ALL_samples_merged_coordinates_intensities_filtered.csv"))
plot_df <- all_merged_filtered %>% filter(sample==target_sample) %>% select(x,y,intensity=all_of(target_glycan))
plot_df$y <- max(plot_df$y,na.rm=TRUE)+min(plot_df$y,na.rm=TRUE)-plot_df$y
q99 <- quantile(plot_df$intensity,0.99,na.rm=TRUE)

p <- ggplot(plot_df,aes(x,y,color=pmin(intensity,q99)))+ geom_point(size=0.4)+ scale_y_reverse()+ coord_fixed()+ scale_color_viridis_c(na.value="black")+ theme_void()+ labs(title=paste(target_sample,":",target_glycan))
ggsave(file.path(out_path,paste0(target_sample,"_",gsub("[: ]","_",target_glycan),".png")),p,width=8,height=8,dpi=300,bg="black")
