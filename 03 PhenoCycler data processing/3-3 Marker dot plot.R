library(dplyr); library(tidyr); library(ggplot2)

markers <- c("LRP2_Morph","VCAM-1_Morph","AQP1_Morph","NaKATPase_Morph","Uromodulin_Morph","pNCC_Morph","Calbindin_Morph","AQP2_Morph","E-cadherin_Morph","Podoplanin_Morph","CD31_Morph","aSMA_Morph","Fibronectin_Morph","CD45_Morph","CD74_Morph","CD206_Morph","Ly6G_Morph","CD4_Morph","CD8a_Morph")
df_dot <- scaled.subset %>% group_by(FastPG_L3) %>% summarise(across(all_of(markers),list(expr=~median(.x,na.rm=TRUE),pct=~mean(.x>0,na.rm=TRUE)*100)),.groups="drop") %>% pivot_longer(-FastPG_L3,names_to=c("marker",".value"),names_pattern="(.*)_(expr|pct)$")

cap <- 2.5
df_dot$expr <- pmin(pmax(df_dot$expr,-cap),cap)
df_dot$marker <- factor(df_dot$marker,levels=markers)
df_dot$FastPG_L3 <- factor(df_dot$FastPG_L3,levels=rev(sort(unique(df_dot$FastPG_L3),method="radix")))

p <- ggplot(df_dot,aes(marker,FastPG_L3,size=pct,color=expr))+geom_point()+scale_size_continuous(range=c(0,6),limits=c(0,100),name="% cells > 0")+scale_color_gradient2(low="#2166ac",mid="white",high="#b2182b",midpoint=-0.5,limits=c(-cap,cap),name="Median Z-score")+theme_minimal(base_size=11)+theme(axis.text.x=element_text(angle=45,hjust=1,size=8),axis.text.y=element_text(size=9),panel.grid=element_blank(),axis.title=element_blank())
ggsave(file.path(out_path,"cluster_marker_dotplot.pdf"),p,width=8.5,height=7,useDingbats=FALSE)
