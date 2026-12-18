library(data.table); library(ggplot2)

in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- in_path
sample_id <- "0873-8"
gly <- as.data.table(readRDS(file.path(in_path,"41G_glycan_within_kidneys.rds")))[sample==sample_id]
cod <- as.data.table(readRDS(file.path(in_path,"41G_scaled_integrated_L3.rds")))[Sample==sample_id]
gly[,`:=`(x_reg=as.numeric(x),y_reg=as.numeric(y))]
cod[,`:=`(x_reg=as.numeric(PosX),y_reg=as.numeric(PosY))]

xmin <- min(c(gly$x_reg,cod$x_reg),na.rm=TRUE); xmax <- max(c(gly$x_reg,cod$x_reg),na.rm=TRUE)
ymin <- min(c(gly$y_reg,cod$y_reg),na.rm=TRUE); ymax <- max(c(gly$y_reg,cod$y_reg),na.rm=TRUE)
gly[,y_plot:=ymax+ymin-y_reg]
cod[,y_plot:=ymax+ymin-y_reg]

base_theme <- theme_void()+theme(plot.background=element_rect(fill="black",color="black"),panel.background=element_rect(fill="black",color="black"),plot.margin=margin(0,0,0,0))

p_gly <- ggplot(gly)+geom_point(aes(x_reg,y_plot),color="#FF3B30",size=0.3,alpha=0.8) + coord_fixed(xlim=c(xmin,xmax),ylim=c(ymin,ymax),expand=FALSE)+base_theme
p_cod <- ggplot(cod)+geom_point(aes(x_reg,y_plot),color="yellow",size=0.12,alpha=0.35) + coord_fixed(xlim=c(xmin,xmax),ylim=c(ymin,ymax),expand=FALSE)+base_theme
p_ovl <- ggplot()+geom_point(data=gly,aes(x_reg,y_plot),color="#FF3B30",size=0.3,alpha=0.8) + geom_point(data=cod,aes(x_reg,y_plot),color="yellow",size=0.12,alpha=0.35) + coord_fixed(xlim=c(xmin,xmax),ylim=c(ymin,ymax),expand=FALSE)+base_theme

ggsave(file.path(out_path,paste0(sample_id,"_glycan_only.png")),p_gly,width=8,height=8,dpi=300,bg="black")
ggsave(file.path(out_path,paste0(sample_id,"_codex_only.png")),p_cod,width=8,height=8,dpi=300,bg="black")
ggsave(file.path(out_path,paste0(sample_id,"_overlay.png")),p_ovl,width=8,height=8,dpi=300,bg="black")
