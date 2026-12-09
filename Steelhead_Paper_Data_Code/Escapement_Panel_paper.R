source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Survival_Functions.R")
library(ggplot2)
library(viridis)
library(gridExtra)
library(patchwork)


pop.names<-c("Coweeman_River","East_Fork_Lewis","Elochoman_River","Grays_Chinook","Kalama_River",
             "Lower_Cowlitz","Lower_Gorge","North_Fork_Toutle","South_Fork_Toutle",
             "Washougal_River")

title.names<-c("Coweeman River","East Fork Lewis River","Elochoman-Skamokawa","Grays-Chinook","Kalama River","Lower Cowlitz River","Lower Gorge Tributaries",
               "North Fork Toutle River","South Fork Toutle River","Washougal River")

plot.list<-list()

for(i in 1:length(pop.names)){

    model<-readRDS(paste0("C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/",
                          pop.names[i],"/",pop.names[i],"_vastmodel_paper.rds"))

  # THis is pretty inefficient, but less inefficient than manually entering it in a spreadsheet
  if(pop.names[i]=="Coweeman_River"){
    SOS.escape<-data.frame(Year=2007:2024,
                           Escapement=c(384,722,602,528,408,256,622,496,940,886,294,
                                        474,354,352,592,234,526,NA))
  }
  if(pop.names[i]=="East_Fork_Lewis"){
    SOS.escape<-data.frame(Year=2007:2024,
                           Escapement=c(448,548,688,336,308,272,488,414,678,984,746,
                                        538,322,728,604,234,328,NA))
  }
  if(pop.names[i]=="Elochoman_River"){
    SOS.escape<-data.frame(Year=2007:2024,
                           Escapement=c(490,666,222,534,442,378,784,502,1244,754,540,
                                        432,586,370,378,606,342,675))
  }
  if(pop.names[i]=="Grays_Chinook"){
    SOS.escape<-data.frame(Year=2007:2024,
                           Escapement=c(724,764,568,422,318,488,834,386,950,1020,792,
                                        426,636,272,358,476,752,473))
  }
  if(pop.names[i]=="Kalama_River"){
    SOS.escape<-data.frame(Year=2007:2024,
                           Escapement=c(101,78,89,83,67,87,82,89,104,98,65,48,24,36,34,62,16,18))
  } 
  if(pop.names[i]=="Lower_Cowlitz"){
    SOS.escape<-data.frame(Year=2013:2024,
                           Escapement=c(558,632,774,979,697,537,333,416,149,624,NA,NA))
  }
  if(pop.names[i]=="Lower_Gorge"){
    SOS.escape<-data.frame(Year=2013:2022,
                           Escapement=c(170,230,272,278,98,198,36,182,110,190))
  }
  if(pop.names[i]=="North_Fork_Toutle"){
    SOS.escape<-data.frame(Year=2007:2023,
                           Escapement=c(570,632,912,510,451,390,478,587,1546,
                                        1142,367,652,214,321,352,555,384))
  }
  if(pop.names[i]=="South_Fork_Toutle"){
    SOS.escape<-data.frame(Year=2007:2024,
                           Escapement=c(548,412,498,274,210,378,972,708,1340,1532,344,624,284,148,744,270,330,NA))
  }
  if(pop.names[i]=="Washougal"){
    SOS.escape<-data.frame(Year=2007:2023,
                           Escapement=c(632,732,418,232,204,306,678,388,648,636,602,
                                        438,130,258,424,370,372))
  }

  if(pop.names[i]%in%c("Lower_Cowlitz","Lower_Gorge")){
    xseq<-seq(from=2014, to=2024, by=2)
  }else{
    xseq<-seq(from=2008, to=2024, by=2)
  }

  model$escapedata$escapetotals$Escape_upper

  label.dat<-data.frame(x=ifelse(pop.names[i]%in%c("Lower_Cowlitz","Lower_Gorge"),2013,2007),
                        y=max(model$escapedata$escapetotals$Escape_upper),
                        label=title.names[i])
  if(pop.names[i]=="North_Fork_Toutle"){
    label.dat$y<-max(SOS.escape$Escapement)
  }

  plot.list[[i]]<-plotEscapement(streamvast = model,
                                 obs.escape = SOS.escape,
                                 ribbons = 50)+
    scale_x_continuous(breaks=xseq,expand = expansion(mult=c(.01,.01)))+
    scale_y_continuous(expand = expansion(mult=c(.01,.01)),limits = c(0,NA))+
    theme(legend.position = "none")+
    geom_label(data=label.dat,aes(x=x,y=y,label=label),hjust=0,vjust=1)+
  ylab("Spawner Abundance")+xlab("Year")
}


png(filename="C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/Figure_8.png",
    height=12,width=9,units = "in",res=300)
plot.list[[1]]+plot.list[[2]]+plot.list[[3]]+plot.list[[4]]+plot.list[[5]]+
  plot.list[[6]]+plot.list[[7]]+plot.list[[8]]+plot.list[[9]]+plot.list[[10]]+
  plot_layout(axis_titles="collect",ncol=2)
dev.off()

