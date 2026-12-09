# R5 streamprep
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
redds<-subset(redds,management_basin=="SF Toutle")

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
surveys<-subset(surveys,management_basin=="SF Toutle")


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

########################################################################################
#################################################################################
SFToutle.root<-LocateRoot(R5hydro[R5hydro$STRM_NAME=="South Fork Toutle River",])
SFT.frame<-frames2[frames2$R5_Frames_Name=="SFToutle",]
SFT.frame<-st_cast(SFT.frame,"LINESTRING")

# SFToutle.basin<-ExtractBasin(shape = R5hydro,root = SFToutle.root,basin = "South Fork Toutle River",
#                              exclude = "North Fork Toutle River",attach.data = F)

# only redo the FixLoops section if necessary; best to just call in
# The South Fork Toutle River has many braided channels that must be manually pruned to make
# a sensible network that matches survey coverage
# SFToutle.basin2<-FixLoops(network = SFToutle.basin,root = SFToutle.root,guides = list(SFToutleF3))
# saveRDS(SFToutle.basin2,file = paste0(filepath,"SFT_basin_no_loops.rds"))
SFToutle.basin2<-readRDS(paste0(filepath,"South_Fork_Toutle/SFT_basin_no_loops.rds"))

# remember to use the un-pruned version of the stream map
SFToutle.surveys<-MakeSurveyTracks(shape = SFToutle.basin2,surveys = surveys,surveys.crs = "wgs84",
                                   survey.coords = c("upper_lon","upper_lat","lower_lon","lower_lat"))
SFToutle.surveys2<-SFToutle.surveys[SFToutle.surveys$St_redds!="Tally Only",]

SFToutle.basin3<-PruneNetwork(network = SFToutle.basin2,root = SFToutle.root,
                              match = c(st_geometry(SFT.frame),st_geometry(SFToutle.surveys2)))
SFToutle.basin4<-SimplifyNetwork(SFToutle.basin3,tolerance = 1200)

# 2000 m
SFToutle.reaches<-AssignReaches(network = SFToutle.basin4,targetsize = 6560)
SFToutle.reaches2<-AttachData(shape = SFToutle.reaches,refshape = R5hydro,fields = c("STRM_NAME"),tolerance = 40)
SFToutle.reaches3<-CheckNetwork(SFToutle.reaches2,root=SFToutle.root)

SFToutle.effort<-AssignEffort(shape = SFToutle.reaches3,surveys = SFToutle.surveys,key = "header_id")
SFToutle.counts<-AssignCounts(shape = SFToutle.reaches3,surveys = SFToutle.surveys,effort = SFToutle.effort,
                              survey.counts = "St_TR",geodata = redds.observed,geodata.counts = "redd_count",
                              geodata.coords = c("redd_longitude","redd_latitude"),geodata.crs = "wgs84",
                              key = "header_id")
SFToutle.data<-FormatCounts(countdata = SFToutle.counts,effort = SFToutle.effort,shape = SFToutle.reaches3,
                            merge = T,key = "header_id")
names(SFToutle.data)[names(SFToutle.data)=="Count"]<-"Redds"


SFToutle.data<-subset(SFToutle.data,Effort>=.05)

st_write(obj=st_transform(st_as_sf(activate(SFToutle.basin2,"edges")),"wgs84"),
         dsn=paste0(filepath,"South_Fork_Toutle/South_Fork_Toutle_background.shp"),append = F)

###############################################################################
###############################################################################
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_VASTutility.R")
library(tinyVAST)

# Read in some data
SFT.vast<-ConstructStreamVAST(countdata = SFToutle.data,
                              reachdata = st_transform(st_as_sf(activate(SFToutle.reaches3,"edges")),"wgs84"),
                              surveydata = st_transform(SFToutle.surveys,"wgs84"),
                              countname = "Redds")

# Note discrepancy in "Day" between time table and vastdata; ought to fix
SFT.vast<-SetTemporalFrame(streamvast=SFT.vast,Time = "Year",
                           startdate = paste0(startyear,"-01-01"),
                           enddate = paste0(endyear,"-06-30"),
                           season=c(1,1,6,30),padyear = T,padhabitat=T)

# This model works best with an additional, iid spatial term
SFT.vast$vastdata$Reachfac<-as.factor(SFT.vast$vastdata$Reach)

SFT.vast$vastmodel<- tinyVAST( data = SFT.vast$vastdata,
                               formula = Redds ~ 1 + s(Statday) + s(Reachfac,bs="re")+offset(log(Effort)),
                               spatial_domain = SFT.vast$vastnetwork,
                               space_columns = c("Lon","Lat"),
                               variable_column = "Species",
                               time_column = "Year",
                               distribution_column = "Dist",
                               space_term="",
                               spacetime_term = "Redds<-Redds,1,rho",
                               family=poisson(),
                               control = tinyVASTcontrol(getJointPrecision = TRUE))

SFT.vast$vastmodel$sdrep

newdata<-MakePredictionData(SFT.vast)
newdata$Reachfac<-as.factor(newdata$Reach)

SFT.vast<-VASTpreds(SFT.vast,makeauc = T,nsims = 500,newdata = newdata)

plotPredictionMap(SFT.vast,mapvar = "pred_Density_SE2")

###############################################################################
###############################################################################
#Survival section
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Survival_Functions.R")
library(INLA)

SOS.escape<-data.frame(Year=2007:2024,
                       Escapement=c(548,412,498,274,210,378,972,708,1340,1532,344,624,284,148,744,270,330,NA))

SFT.box<-st_bbox(st_transform(SFT.vast$reachdata,crs="wgs84"))

survival.surveys<-SFT.vast$surveydata[SFT.vast$surveydata$Year!=2020 &
                                        SFT.vast$surveydata$St_redds!="Tally Only",]
SFT.vast2<-SFT.vast
SFT.vast2$surveydata<-survival.surveys

SFT.redd.data<-MakeReddSurvival(streamvast = SFT.vast2,redds = redds,redd.ids = "redd_name_txt",
                                redd.coords = c("redd_longitude","redd_latitude"),
                                redd.crs = "wgs84",redd.status = "redd_status",survey.tol = 250)
SFT.mat<-AdjacencyMatrix(SFT.vast$reachdata)
SFT.redd.data<-SFT.redd.data[SFT.redd.data$complete,]
missing.years<-SFT.vast$timetable$Year[SFT.vast$timetable$Year%in%SFT.redd.data$Year==F]
missing.dat<-SFT.redd.data[1:length(missing.years),]
missing.dat[,]<-NA
missing.dat$Year<-missing.years
SFT.redd.data<-rbind(missing.dat,SFT.redd.data)

SFT.inla.surv<-inla.surv(time=SFT.redd.data$min.duration/30,event=rep(3,nrow(SFT.redd.data)),
                         time2 = SFT.redd.data$max.duration/30)
SFT.inla<-inla(SFT.inla.surv~f(Year,model="rw1")+f(Reach,model="besag",graph = SFT.mat),
               data=SFT.redd.data,family="gamma.surv",control.compute = list(waic=T,config=T))

SFT.vast<-SurvivalTable(model = SFT.inla,nsims=500,extrayears = 2020,
                        streamvast = SFT.vast,mult=30)
SFT.vast<-MakeEscapement(streamvast = SFT.vast,mult=1.62)

plotEscapement(streamvast = SFT.vast,obs.escape = SOS.escape,ribbons = 50)

saveRDS(object = SFT.vast,file = paste0(filepath,"/South_Fork_Toutle/South_Fork_Toutle_vastmodel_paper.rds"))
# SFT.vast<-readRDS(paste0(filepath,"/South_Fork_Toutle/South_Fork_Toutle_vastmodel_paper.rds"))

###############################################################################
# Cross Validation

cv.out<-StreamVASTCV(streamvast = SFT.vast,redd.data = SFT.redd.data)
saveRDS(cv.out,file = paste0(filepath,"South_Fork_Toutle/cvdata.rds"))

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
SFT.background<-st_transform(st_as_sf(activate(SFToutle.basin2,"edges")),"wgs84")
SFT.box<-basemapR::expand_bbox(bbox = st_bbox(SFT.vast$reachdata),X = -1000,
                               Y=1000,X2=-1200,Y2=1700)
SFT.basemap<-base_map(bbox = SFT.box,basemap = "positron",increase_zoom = 4,
                      API = APIkey)

reach.surv.dat<-aggregate(SFT.vast$survivaltable$ExpLife,by=list(Reach=SFT.vast$survivaltable$Reach),FUN=median)

surv.map<-ggplot()+SFT.basemap+
  geom_sf(data=SFT.background,col="#005BAC",alpha=.25)+
  geom_sf(data=SFT.vast$reachdata,col=1,lwd=2)+
  geom_sf(data=cbind(SFT.vast$reachdata,reach.surv.dat$x),aes(col=reach.surv.dat.x),linewidth=1.2)+
  coord_sf(xlim = SFT.box[c(1,3)],ylim = SFT.box[c(2,4)],expand=F)+
  theme_bw()+scale_color_viridis("Days",option = "plasma")+
  theme(legend.position = c(.01,.01),legend.justification = c(0,0))+
  annotation_scale(style="bar",bar_cols=1,height=unit(.15,"cm"),width_hint=.075,pad_x = unit(2.5,"cm"))

png(filename= paste0(filepath,"South_Fork_Toutle/Supplemental_18.png"),width = 6,height = 4,units = "in",res = 300)
print(surv.map)
dev.off()

# Supplemental 2
orig.eval<-subset(SFT.vast$eval,Original)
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
qq.plot<-DharmaQQplot(SFT.vast)+
  geom_label(data=qq.label,aes(x=x,y=y,label=label),vjust=1,hjust=1)

dharm.label2<-data.frame(x=1,y=1,label="C")
dharm<-Dharmaplot(SFT.vast,.15,alpha = .25)+
  geom_label(data=dharm.label2,aes(x=x,y=y,label=label),hjust=1,vjust=1)



esc.cor<-cor(cv.out$EscapeCV$Escape,cv.out$EscapeCV$CVescape,use="complete.obs")
esc.label<-data.frame(x=min(cv.out$EscapeCV$Escape),y=max(cv.out$EscapeCV$Escape),
                      label=paste0("r = ",round(esc.cor,2)))
esc.label2<-data.frame(x=max(cv.out$EscapeCV$Escape),y=max(cv.out$EscapeCV$Escape),
                       label="D")

cv.escape<-ggplot(data=cv.out$EscapeCV)+
  geom_point(aes(x=CVescape,y=Escape),alpha=.25)+
  geom_abline(slope = 1,intercept = 0,col=2,linetype=2,linewidth=1)+
  geom_label(data=esc.label,aes(x=x,y=y,label=label),hjust=0,vjust=1)+
  geom_label(data=esc.label2,aes(x=x,y=y,label=label),hjust=1,vjust=1)+
  scale_x_continuous(transform = "log10",breaks = c(.01,.1,1,10,100),labels = c(.01,.1,1,10,100))+
  scale_y_continuous(transform = "log10",breaks = c(.01,.1,1,10,100),labels = c(.01,.1,1,10,100))+
  theme_bw()+ylab("Spawner Abundance")+xlab("Spawner Abundance (Cross-validated)")

png(filename= paste0(filepath,"South_Fork_Toutle/Supplemental_19.png"),width = 8,height = 8,units = "in",res = 300)
gridExtra::grid.arrange(grobs=list(res,qq.plot,dharm,cv.escape),ncol=2,nrow=2)
dev.off()

