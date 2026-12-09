library(sf)
library(ggplot2)
library(viridis)
library(basemapR)
library(gridExtra)


pop.names<-c("Coweeman_River","East_Fork_Lewis","Elochoman_River","Grays_Chinook","Kalama_River",
             "Lower_Cowlitz","Lower_Gorge","MAG","North_Fork_Toutle","South_Fork_Toutle",
             "Washougal_River")


ktable<-data.frame(Pop=pop.names,Years=NA,Area=NA,HabReaches=NA,Effort=NA,Coverage=NA,
                   Seaonal=NA,Annual=NA,Spatial=NA,SpTemp=NA,corP=NA,RMSE=NA,CVcorP=NA,
                   CVRMSE=NA,DevExp=NA,Kappa=NA,Distance=NA,Redd_Life=NA,CVescapeP=NA,MAEescape=NA,
                   MAPEescape=NA)


for(i in 1:length(pop.names)){
  
  model<-readRDS(paste0("C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/",
                        pop.names[i],"/",pop.names[i],"_vastmodel_paper.rds"))
  
  print(model$vastmodel$call)
  x<-model$vastmodel$sdrep$par.fixed
  y<-sqrt(diag(model$vastmodel$sdrep$cov.fixed))
  
  
  ktable$Years[i]<-paste(range(model$timetable$Runyear),collapse=" - ")
  ktable$Seaonal[i]<-y[names(y)=="log_lambda"][1]
  ktable$Area[i]<-round(sum(st_length(model$reachdata[model$reachdata$habitat==1,])/1000),1)
  ktable$HabReaches[i]<-sum(model$reachdata$habitat)
  eff<-aggregate(list(Effort=model$countdata$Effort),by=list(Year=model$countdata$Year),FUN=sum)
  ktable$Effort[i]<-round(mean(eff$Effort),1)
  
  good.dates<-model$countdata$Day>31
  
  Event.dat<-aggregate(list(Events=model$countdata$Effort[good.dates]),
                       by=list(Reach=model$countdata$Reach[good.dates],
                               Year=model$countdata$Year[good.dates]),FUN=length)
  Event.dat$Covered<-as.integer(Event.dat$Events>=1)
  
  Event.dat2<-aggregate(Event.dat$Covered,by=list(Event.dat$Year),FUN=sum)
  ktable$Coverage[i]<-round(mean(Event.dat2$x/sum(model$reachdata$habitat))*100,1)
  
  if(pop.names[i]=="Kalama_River"){
    ktable$Annual[i]<-y[names(y)=="log_lambda"][3]
    ktable$Spatial[i]<-y[names(y)=="log_lambda"][2]
  }else{
    ktable$Annual[i]<-y[names(y)=="log_lambda"][2]
    ktable$Spatial[i]<-y[names(y)=="theta_z"][1]
    ktable$SpTemp[i]<-y[names(y)=="beta_z"][1]
    ktable$Kappa[i]<-x[names(x)=="log_kappa"]
    ktable$Distance[i]<--round(log(.1)/exp(x[names(x)=="log_kappa"]),2)
  }
  
  orig.eval<-subset(model$eval,Original)
  
  ktable$corP[i]<-round(cor(orig.eval$Density,orig.eval$fit_Density),2)
  ktable$RMSE[i]<-round(sqrt(sum((orig.eval$Density-orig.eval$fit_Density)^2)/nrow(orig.eval)),2)
  ktable$DevExp[i]<-round(model$stats$dev_exp,2)
  ktable$Redd_Life[i]<-round(median(model$survivaltable$ExpLife),1)
  
  if(pop.names[i]!="Kalama_River"){
    cvdata<-readRDS(paste0("C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/",
                           pop.names[i],"/cvdata.rds"))
    cv.eval<-subset(cvdata$EvalCV,Original)
 
    ktable$CVcorP[i]<-round(cor(cv.eval$Density,cv.eval$CV_density),2)
    ktable$CVRMSE[i]<-round(sqrt(sum((cv.eval$Density-cv.eval$CV_density)^2)/nrow(cv.eval)),2)
    ktable$CVescapeP[i]<-round(cor(cvdata$EscapeCV$Escape,cvdata$EscapeCV$CVescape,use = "complete.obs"),2)
    ktable$MAEescape[i]<-round(mean(abs(cvdata$EscapeCV$Escape-cvdata$EscapeCV$CVescape),na.rm=T),2)
    ktable$MAPEescape[i]<-round(mean(abs(cvdata$EscapeCV$Escape-cvdata$EscapeCV$CVescape)/cvdata$EscapeCV$Escape,na.rm=T),2)
  }
}

ktable

ktable[,c("Pop","corP","CVcorP")]
ktable[,c("Pop","RMSE","CVRMSE")]

summary(ktable$corP-ktable$CVcorP)
summary(ktable$CVRMSE-ktable$RMSE)

hist(ktable$corP-ktable$CVcorP)
hist(ktable$CVRMSE-ktable$RMSE)
