
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_VASTutility.R")
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_shapeprep.R")

library(sf)
library(ggplot2)
library(viridis)
library(lwgeom)
library(basemapR)
library(gridExtra)
library(ggspatial)

big.box<-c(-124.09388,44.79141,-121.33568,46.88340)
names(big.box)<-c("xmin","ymin","xmax","ymax")
big.box<-st_bbox(big.box)

pop.names<-c("Coweeman_River","East_Fork_Lewis","Elochoman_River","Grays_Chinook","Kalama_River","Lower_Cowlitz",
             "Lower_Gorge","MAG","North_Fork_Toutle","South_Fork_Toutle",
             "Washougal_River")

map.list<-list()
frame.list<-list()

max.value<-2.5

for(i in 1:length(pop.names)){
  model<-readRDS(paste0("C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/",
                        pop.names[i],"/",pop.names[i],"_vastmodel_paper.rds"))
  frame<-st_read(paste0("C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/",
                                       pop.names[i],"/",pop.names[i],"_background.shp"))

  datareach<-stats::aggregate(model$preds[,"pred_Density"],by=list(Reach=model$preds[,model$reachname]),FUN=mean)
  facet.vec<-NA
  facet.name<-"group"

  reachdata<-sf::st_transform(model$reachdata,"wgs84")

  reachplot<-sf::st_as_sf(rep(sf::st_geometry(reachdata),times=length(facet.vec)))
  reachplot$reach<-rep(as.data.frame(reachdata)[,model$reachname],times=length(facet.vec))
  reachplot$vastid<-reachdata$vastid
  reachplot$habitat<-reachdata$habitat
  reachplot$group<-facet.vec
  reachplot$preds<-NA
  for(j in 1:nrow(reachplot)){
    if(reachplot$habitat[j]==T){
      if(length(facet.vec)>1){
        reachplot$preds[j]<-datareach$x[datareach$Reach==reachplot$reach[j] &
                                          datareach[,facet.name]==reachplot$group[j]]
      }else{
        reachplot$preds[j]<-datareach$x[datareach$Reach==reachplot$reach[j]]
      }
    }
  }

  reachplot$preds[reachplot$preds>max.value]<-max.value
  reachplot$preds[is.na(reachplot$preds)]<-0
  reachplot$preds[model$reachdata$habitat==F]<-NA

  map.list[[i]]<-reachplot
  frame.list[[i]]<-frame
}

names(map.list)<-pop.names
names(frame.list)<-pop.names

polys<-st_read("C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/NOAA_polygons.shp")
polys$Label<-c("Coweeman River","East Fork Lewis River","Kalama River","Lower Cowlitz River","Lower Gorge Tributaries",
               "North Fork Toutle River","South Fork Toutle River","Washougal River","Grays-Chinook",
               "Elochoman-Skamokawa","Mill-Abernathy-Germany")


# Need to fix the Lower Gorge Polygon
R5hydro<-R5hydro<-st_read("C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/Region_5_hydro/R5_Stream_Layer.shp")
R5hydro<-st_zm(R5hydro)
R5hydro<-st_cast(R5hydro,"LINESTRING",warn = F)
R5hydro<-st_transform(R5hydro,"wgs84")

Columbia<-subset(R5hydro,STRM_NAME=="Columbia River")

LG.index<-which(polys$Label=="Lower Gorge Tributaries")
LG.poly<-polys[LG.index,]
new.LG.poly<-st_collection_extract(st_split(LG.poly,Columbia),"POLYGON")[1,]
polys$geometry[LG.index]<-st_geometry(new.LG.poly)

# Reorder the labels for plotting
polys$Label<-factor(polys$Label,levels = c("Grays-Chinook","Elochoman-Skamokawa",
                                           "Mill-Abernathy-Germany","Lower Cowlitz River",
                                           "North Fork Toutle River","South Fork Toutle River",
                                           "Coweeman River","Kalama River","East Fork Lewis River",
                                           "Washougal River","Lower Gorge Tributaries"))

# The basemapR package has not been updated in some time and I made a few extra modifications
source("C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/Basemap_modified.R")

APIkey<-"cb1_3x6l_1_8b6454b53a7965643f1cae0d"
big.basemap<-base_map(bbox = big.box,basemap = "positron",nolabels = T,
                                increase_zoom = 4,API=APIkey)

png(filename = "C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/Popmap.png",
    width = 8,height = 6,res = 300,units = "in")
ggplot()+big.basemap+
  geom_sf(data=polys,aes(fill=Label),col="gray35",linewidth=1)+
  scale_fill_viridis("Population",alpha=.75,discrete = T)+
  coord_sf(xlim=c(-123.99,-121.8))+
  theme_bw()+theme(legend.position = c(.01,.01),legend.justification = c(0,0))+
  annotation_scale(style="bar",bar_cols=1,height=unit(.15,"cm"),width_hint=.1,
                   pad_x = unit(5,"cm"))
dev.off()

png(filename = "C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/Big_Density_map.png",
    width = 8,height = 6,res = 300,units = "in")
ggplot()+big.basemap+
  geom_sf(data=polys,aes(fill=Label),col="gray35",linewidth=1)+
  scale_fill_viridis("Population",alpha=.25,discrete = T)+
  geom_sf(data=frame.list[[1]],col="#005BAC",alpha=.5,linewidth=.2)+
  geom_sf(data=frame.list[[2]],col="#005BAC",alpha=.5,linewidth=.2)+
  geom_sf(data=frame.list[[3]],col="#005BAC",alpha=.5,linewidth=.2)+
  geom_sf(data=frame.list[[4]],col="#005BAC",alpha=.5,linewidth=.2)+
  geom_sf(data=frame.list[[5]],col="#005BAC",alpha=.5,linewidth=.2)+
  geom_sf(data=frame.list[[6]],col="#005BAC",alpha=.5,linewidth=.2)+
  geom_sf(data=frame.list[[7]],col="#005BAC",alpha=.5,linewidth=.2)+
  geom_sf(data=frame.list[[8]],col="#005BAC",alpha=.5,linewidth=.2)+
  geom_sf(data=frame.list[[9]],col="#005BAC",alpha=.5,linewidth=.2)+
  geom_sf(data=frame.list[[10]],col="#005BAC",alpha=.5,linewidth=.2)+
  geom_sf(data=frame.list[[11]],col="#005BAC",alpha=.5,linewidth=.2)+
  geom_sf(data=map.list[[1]],linewidth=1.1)+
  geom_sf(data=map.list[[2]],linewidth=1.1)+
  geom_sf(data=map.list[[3]],linewidth=1.1)+
  geom_sf(data=map.list[[4]],linewidth=1.1)+
  geom_sf(data=map.list[[5]],linewidth=1.1)+
  geom_sf(data=map.list[[6]],linewidth=1.1)+
  geom_sf(data=map.list[[7]],linewidth=1.1)+
  geom_sf(data=map.list[[8]],linewidth=1.1)+
  geom_sf(data=map.list[[9]],linewidth=1.1)+
  geom_sf(data=map.list[[10]],linewidth=1.1)+
  geom_sf(data=map.list[[11]],linewidth=1.1)+
  geom_sf(data=map.list[[1]],aes(col=preds),linewidth=.8)+
  geom_sf(data=map.list[[2]],aes(col=preds),linewidth=.8)+
  geom_sf(data=map.list[[3]],aes(col=preds),linewidth=.8)+
  geom_sf(data=map.list[[4]],aes(col=preds),linewidth=.8)+
  geom_sf(data=map.list[[5]],aes(col=preds),linewidth=.8)+
  geom_sf(data=map.list[[6]],aes(col=preds),linewidth=.8)+
  geom_sf(data=map.list[[7]],aes(col=preds),linewidth=.8)+
  geom_sf(data=map.list[[8]],aes(col=preds),linewidth=.8)+
  geom_sf(data=map.list[[9]],aes(col=preds),linewidth=.8)+
  geom_sf(data=map.list[[10]],aes(col=preds),linewidth=.8)+
  geom_sf(data=map.list[[11]],aes(col=preds),linewidth=.8)+
  scale_color_viridis("Redds/km",option="turbo",begin = .1, end =.9,na.value="grey75")+
  coord_sf(xlim=c(-123.99,-121.8))+
  theme_bw()+theme(legend.position = c(.01,.01),legend.justification = c(0,0),
                   legend.box="horizontal",legend.box.just = "bottom")+
  guides(fill  = guide_legend(order = 1),color = guide_colorbar(order = 2))+
  annotation_scale(style="bar",bar_cols=1,height=unit(.15,"cm"),width_hint=.1,
                   pad_x = unit(7.5,"cm"))
dev.off()
