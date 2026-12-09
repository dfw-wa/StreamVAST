# R5 streamprep
# This script makes a slightly altered version that is restricted to just the Kalama proper
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_shapeprep.R")
library(sf)
library(sfnetworks)
library(ggplot2)

filepath<-"C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/"

startyear<-2007
endyear<-2024

redds<-read.csv(paste0(filepath,"All_tws_steelhead_redds.csv"))
redds$day<-as.integer(strftime(x = strptime(x=redds$survey_date,format="%m/%d/%Y"),format="%j"))
redds$Year<-as.integer(strftime(x = strptime(x=redds$survey_date,format="%m/%d/%Y"),format="%Y"))

# prune out all but winter run
redds<-subset(redds,day<=181)
redds<-subset(redds,Year>=startyear & Year<=endyear)

redds<-subset(redds,is.na(redd_longitude)==F)
redds<-subset(redds,management_basin=="Kalama")

redds.observed<-subset(redds,redd_status%in%c("NR","SV"))

# load int he overall stream layer
R5hydro<-st_read(paste0(filepath,"Region_5_hydro/R5_Stream_Layer.shp"))
R5hydro<-st_transform(R5hydro,crs=2286)
R5hydro<-st_zm(R5hydro)
R5hydro<-st_cast(R5hydro,"LINESTRING",warn = F)

# Fix the Rock creek naming maddness
R5hydro$STRM_NAME[R5hydro$STRM_NAME=="Rock Creek" & is.na(R5hydro$STRM_NAME)==F]<-paste0("Rock Creek ",LETTERS[1:11])

# Let's grab the surveys, and filter down to steelhead
surveys0<-read.csv(paste0(filepath,"All_tws_steelhead_surveys.csv"))
surveys0$Year<-as.integer(format(as.Date(surveys0$survey_date),format="%Y"))
surveys0$Day<-as.integer(format(as.Date(surveys0$survey_date),format="%j"))
surveys0$Mon<-as.integer(format(as.Date(surveys0$survey_date),format="%m"))

surveys<-surveys0[which(is.na(surveys0$st_redd_survey_type)==F),]
surveys<-surveys[which(surveys$st_redd_survey_type!="No Redd Count"),]
surveys<-surveys[which(is.na(surveys$no_survey_reason)),]
surveys<-surveys[-which(surveys$water_visibility=="Poor"),]

surveys<-subset(surveys,Day<=181)
surveys<-subset(surveys,Year>=startyear & Year<=endyear)
surveys<-subset(surveys,management_basin=="Kalama")


good.cols<-c("header_id","survey_date","return_yr","gear","survey_method","survey_type",
             "water_visibility","stream_name","stream_reach_code","upper_lon","upper_lat",
             "lower_lon","lower_lat","management_basin","subpopulation","st_survey_count_type",
             "st_redd_survey_type","st_new_redds","st_total_redds","Year","Day","Mon")

surveys<-surveys[,names(surveys)%in%good.cols]
names(surveys)[names(surveys)=="survey_date"]<-"Date"
names(surveys)[names(surveys)=="return_yr"]<-"Runyear"
names(surveys)[names(surveys)=="survey_method"]<-"Method"
names(surveys)[names(surveys)=="survey_type"]<-"Type"
names(surveys)[names(surveys)=="stream_name"]<-"Stream"
names(surveys)[names(surveys)=="water_visibility"]<-"Vis"
names(surveys)[names(surveys)=="stream_reach_code"]<-"Str_code"
names(surveys)[names(surveys)=="management_basin"]<-"Pop"
names(surveys)[names(surveys)=="subpopulation"]<-"Subpop"
names(surveys)[names(surveys)=="st_survey_count_type"]<-"St_count"
names(surveys)[names(surveys)=="st_redd_survey_type"]<-"St_redds"
names(surveys)[names(surveys)=="st_new_redds"]<-"St_NR"
names(surveys)[names(surveys)=="st_total_redds"]<-"St_TR"

noLL.surveys<-surveys[which(is.na(surveys$lower_lat)),]
surveys<-surveys[is.na(surveys$lower_lat)==F,]

# Now bring in the sampling frames
frames<-st_read(paste0(filepath,"Sthd_Frames_And_Pops.gdb/a0000000a.gdbtable"))
frames2<-st_transform(frames,crs=2286)
sort(frames$R5_Frames_Name)


#############################################################################
# Kalama River, mostly goes very smooth
Kal.frame<-st_cast(frames2[frames2$R5_Frames_Name=="Kalama_STWI",],"LINESTRING")
Kal.root<-LocateRoot(R5hydro[R5hydro$STRM_NAME=="Kalama River",])

# The Kalama frame includes a number of places that aren't part of the Kalama River
Kal.basin<-ExtractBasin(shape = R5hydro,root = Kal.root,basins = "Kalama River",attach.data = F)

Kal.surveys<-MakeSurveyTracks(shape = st_as_sf(activate(Kal.basin,"edges")),surveys = surveys,
                              survey.coords = c("upper_lon","upper_lat","lower_lon","lower_lat"),
                              surveys.crs = "wgs84")

Kal.surveys2<-Kal.surveys[Kal.surveys$St_redds!="Tally Only",]

Kal.basin2<-PruneNetwork(network = Kal.basin,root=Kal.root,
                               match = rbind(st_as_sf(st_geometry(Kal.frame)),
                                             st_as_sf(st_geometry(Kal.surveys2))))

Kal.basin3<-SimplifyNetwork(Kal.basin2,root = Kal.root)
Kal.basin4<-AttachData(shape = Kal.basin3,refshape = R5hydro,fields = "STRM_NAME")

Kal.reaches<-AssignReaches(network = Kal.basin4,targetsize = 6560)
Kal.reaches2<-CheckNetwork(network = Kal.reaches,root = Kal.root)
Kal.edges<-st_as_sf(activate(Kal.reaches2,"edges"))

Kal.effort<-AssignEffort(shape = Kal.edges,surveys = Kal.surveys,key = "header_id")
Kal.counts<-AssignCounts(shape = Kal.edges,surveys = Kal.surveys,effort = Kal.effort,
                         survey.counts = "St_TR",geodata = redds.observed,geodata.counts = "redd_count",
                         geodata.coords = c("redd_longitude","redd_latitude"),geodata.crs = "wgs84",
                         key = "header_id")
Kal.data<-FormatCounts(countdata = Kal.counts,effort = Kal.effort,shape = Kal.edges,
                       merge = T,key = "header_id")
names(Kal.data)[names(Kal.data)=="Count"]<-"Redds"

st_write(st_transform(st_as_sf(activate(Kal.basin,"edges")),"wgs84"),dsn=paste0(filepath,"Kalama_River/Kalama_River_background.shp"),append=F)

###################################################################################
###################################################################################
###################################################################################
# Begin modelling
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_VASTutility.R")
library(tinyVAST)

Kal.vast<-ConstructStreamVAST(countdata = Kal.data,
                              reachdata = st_transform(Kal.edges,"wgs84"),
                              surveydata = st_transform(Kal.surveys,"wgs84"),
                              countname = "Redds")

Kal.vast<-SetTemporalFrame(streamvast=Kal.vast,Time = "Year",startdate = paste0(startyear,"-01-01"),
                           enddate = paste0(endyear,"-06-30"),season=c(1,1,6,30),
                           padyear = T,padhabitat=T)
Kal.vast$vastdata$Reachfac<-as.factor(Kal.vast$vastdata$Reach)


Kal.vast$vastmodel<-vastmodel <- tinyVAST( data = Kal.vast$vastdata,
                            formula = Redds ~ 1 + s(Statday) + s(Reachfac,bs="re") + s(Year,bs="ps",m=1) + offset(log(Effort)),
                            spatial_domain = Kal.vast$vastnetwork,
                            space_columns = c("Lon","Lat"),
                            variable_column = "Species",
                            time_column = "Year",
                            distribution_column = "Dist",
                            #space_term ="",
                            #spacetime_term = "",
                            family=poisson(),
                            control = tinyVASTcontrol(getJointPrecision = TRUE))


Kal.vast$vastmodel$sdrep

newdata<-MakePredictionData(streamvast = Kal.vast)
newdata$Reachfac<-as.factor(newdata$Reach)

Kal.vast<-VASTpreds(streamvast = Kal.vast,newdata = newdata,makeauc = T,nsims = 500)
Kal.vast$stats

plotPredictionMap(streamvast = Kal.vast,mapvar = "pred_Density_SE2")

############################################################################################
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Survival_Functions.R")
library(INLA)

SOS.escape<-data.frame(Year=2007:2024,
                       Escapement=c(101,78,89,83,67,87,82,89,104,98,65,48,24,36,34,62,16,18))

Kal.box<-st_bbox(st_transform(Kal.vast$reachdata,crs="wgs84"))

survival.surveys<-Kal.vast$surveydata[Kal.vast$surveydata$Year!=2020 &
                                        Kal.vast$surveydata$St_redds!="Tally Only",]
Kal.vast2<-Kal.vast
Kal.vast2$surveydata<-survival.surveys

Kal.mat<-AdjacencyMatrix(Kal.vast$reachdata)

Kal.redd.data<-MakeReddSurvival(streamvast = Kal.vast2,redds = redds,redd.ids = "redd_name_txt",
                           redd.coords = c("redd_longitude","redd_latitude"),
                           redd.crs = "wgs84",redd.status = "redd_status",survey.tol = 250)
Kal.redd.data<-Kal.redd.data[Kal.redd.data$complete,]

table(Kal.redd.data[,c("Year","Reach")])

# Add in missing years for INLA prediction
missing.years<-Kal.vast$timetable$Year[Kal.vast$timetable$Year%in%Kal.redd.data$Year==F]
missing.dat<-Kal.redd.data[1:length(missing.years),]
missing.dat[,]<-NA
missing.dat$Year<-missing.years
Kal.redd.data<-rbind(missing.dat,Kal.redd.data)

Kal.inla.surv<-inla.surv(time=Kal.redd.data$min.duration/30,event=rep(3,nrow(Kal.redd.data)),time2 = Kal.redd.data$max.duration/30)
Kal.inla<-inla(Kal.inla.surv~f(Year,model="rw1")+f(Reach,model="besag",graph = Kal.mat),
               data=Kal.redd.data,family="gamma.surv",control.compute = list(waic=T,config=T))
summary(Kal.inla)
Kal.inla$summary.random

Kal.vast<-SurvivalTable(model = Kal.inla,nsims=500,
                        streamvast = Kal.vast,mult=30)
Kal.vast<-MakeEscapement(streamvast = Kal.vast,mult=1.62)

plotEscapement(streamvast = Kal.vast,obs.escape = SOS.escape,ribbons = 50)

saveRDS(object = Kal.vast,file = paste0(filepath,"Kalama_River/Kalama_River_vastmodel_paper.rds"))
# Kal.vast<-readRDS(paste0(filepath,"Kalama_River/Kalama_River_vastmodel_paper.rds"))
###############################################################################
# Cross Validation

cv.out<-StreamVASTCV(streamvast = Kal.vast,redd.data = Kal.redd.data)
saveRDS(cv.out,file = paste0(filepath,"Kalama_River/cvdata.rds"))

###############################################################################
###############################################################################
# Figures
APIkey<-"cb1_3x6l_1_8b6454b53a7965643f1cae0d"

library(basemapR)
library(viridis)
library(gridExtra)
library(ggspatial)

# The basemapR package has not been updated in some time and I made a few extra modifications
source("C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/Basemap_modified.R")

# Supplemental 1
Kal.background<-st_transform(st_as_sf(activate(Kal.basin,"edges")),"wgs84")
Kal.box<-basemapR::expand_bbox(bbox = st_bbox(Kal.vast$reachdata),X = -1000,
                               Y=1000,X2=-1200,Y2=1700)
Kal.basemap<-base_map(bbox = Kal.box,basemap = "positron",increase_zoom = 4,
                      API = APIkey)

reach.surv.dat<-aggregate(Kal.vast$survivaltable$ExpLife,by=list(Reach=Kal.vast$survivaltable$Reach),FUN=median)

surv.map<-ggplot()+Kal.basemap+
  geom_sf(data=Kal.background,col="#005BAC",alpha=.25)+
  geom_sf(data=Kal.vast$reachdata,col=1,lwd=2)+
  geom_sf(data=cbind(Kal.vast$reachdata,reach.surv.dat$x),aes(col=reach.surv.dat.x),linewidth=1.2)+
  coord_sf(xlim = Kal.box[c(1,3)],ylim = Kal.box[c(2,4)],expand=F)+
  theme_bw()+scale_color_viridis("Days",option = "plasma")+
  theme(legend.position = c(.99,.99),legend.justification = c(1,1))+
  annotation_scale(style="bar",bar_cols=1,height=unit(.15,"cm"),width_hint=.075)

png(filename= paste0(filepath,"Kalama_River/Supplemental_9.png"),width = 6,height = 4,units = "in",res = 300)
print(surv.map)
dev.off()

# Supplemental 2
orig.eval<-subset(Kal.vast$eval,Original)
dat.r<-cor(orig.eval$Density,orig.eval$fit_Density)
dat.RMSE<-sqrt(sum((orig.eval$Density-orig.eval$fit_Density)^2)/nrow(orig.eval))
dat.label<-data.frame(x=1,y=max(orig.eval$Density+1),
                      lab=paste0("r = ",round(dat.r,2),
                                 "\nRMSE = ",round(dat.RMSE,2)))
res.label<-data.frame(x=max(orig.eval$fit_Density+1),y=max(orig.eval$Density+1),
                      label="A")
res<-ggplot(data=orig.eval)+
  geom_point(aes(x=fit_Density+1,y=Density+1),alpha=.25)+
  geom_abline(slope = 1,intercept = 0,col=2,linetype=2,linewidth=1)+
  theme_bw()+xlab("Predicted Density+1")+ylab("Observed Density+1")+
  geom_label(data=dat.label,aes(x=x,y=y,label=lab),hjust=0,vjust=1)+
  scale_x_log10()+scale_y_log10()+
  geom_label(data=res.label,aes(x=x,y=y,label=label),vjust=1,hjust=1)

qq.label<-data.frame(x=1,y=1,label="B")
qq.plot<-DharmaQQplot(Kal.vast)+
  geom_label(data=qq.label,aes(x=x,y=y,label=label),vjust=1,hjust=1)

dharm.label2<-data.frame(x=1,y=1,label="C")
dharm<-Dharmaplot(Kal.vast,.15,alpha = .25)+
  geom_label(data=dharm.label2,aes(x=x,y=y,label=label),hjust=1,vjust=1)

esc.cor<-cor(cv.out$EscapeCV$Escape,cv.out$EscapeCV$CVescape,use="complete.obs")
esc.label<-data.frame(x=min(cv.out$EscapeCV$Escape),y=max(cv.out$EscapeCV$Escape),
                      label=paste0("r = ",round(esc.cor,2)))
esc.label2<-data.frame(x=max(cv.out$EscapeCV$Escape),y=max(cv.out$EscapeCV$Escape),
                       label="D")

# cv.escape<-ggplot(data=cv.out$EscapeCV)+
#   geom_point(aes(x=CVescape,y=Escape),alpha=.25)+
#   geom_abline(slope = 1,intercept = 0,col=2,linetype=2,linewidth=1)+
#   geom_label(data=esc.label,aes(x=x,y=y,label=label),hjust=0,vjust=1)+
#   geom_label(data=esc.label2,aes(x=x,y=y,label=label),hjust=1,vjust=1)+
#   scale_x_continuous(transform = "log10",breaks = c(.01,.1,1,10,100),labels = c(.01,.1,1,10,100))+
#   scale_y_continuous(transform = "log10",breaks = c(.01,.1,1,10,100),labels = c(.01,.1,1,10,100))+
#   theme_bw()+ylab("Spawner Abundance")+xlab("Spawner Abundance (Cross-validated)")

png(filename= paste0(filepath,"Kalama_River/Supplemental_10.png"),width = 8,height = 8,units = "in",res = 300)
gridExtra::grid.arrange(grobs=list(res,qq.plot,dharm),ncol=2,nrow=2)
dev.off()
