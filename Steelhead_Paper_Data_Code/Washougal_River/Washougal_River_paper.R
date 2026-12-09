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
redds<-subset(redds,management_basin=="Washougal")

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
surveys<-subset(surveys,management_basin=="Washougal")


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
# Washougal
Wash.frame<-st_cast(frames2[frames2$R5_Frames_Name=="Washougal_STWI",],"LINESTRING")
Wash.root<-LocateRoot(R5hydro[which(R5hydro$STRM_NAME=="Washougal River"),])

Wash.basin<-ExtractBasin(shape = R5hydro,root = Wash.root,basins = "Washougal River",
                         exclude = c("Columbia River"),upper=c(-122.396,45.597),upper.crs = "wgs84",attach.data = F)

Wash.surveys<-MakeSurveyTracks(shape = st_as_sf(activate(Wash.basin,"edges")),surveys = surveys,
                               survey.coords = c("upper_lon","upper_lat","lower_lon","lower_lat"),
                               surveys.crs = "wgs84")

# move the root slightly
Wash.basin2<-RootNetwork(network = Wash.basin,root = c(-122.399,45.579),root.crs = "wgs84")
Wash.root2<-LocateRoot(Wash.basin2)

Wash.surveys2<-Wash.surveys[Wash.surveys$Sthd_rsurvey!="Tally Only",]
Wash.basin3<-PruneNetwork(network = Wash.basin2,root=Wash.root2,
                               match = rbind(st_as_sf(st_geometry(Wash.frame)),
                                             st_as_sf(st_geometry(Wash.surveys2))))
Wash.basin4<-SimplifyNetwork(Wash.basin3,root = Wash.root2,)
Wash.basin4<-SimplifyNetwork(Wash.basin4,root=Wash.root2)

#As far as I know, everything is habitat
Wash.reaches<-AssignReaches(network = Wash.basin4,targetsize = 6560)
Wash.reaches2<-AttachData(shape = Wash.reaches,refshape = R5hydro,fields = "STRM_NAME")
Wash.reaches3<-CheckNetwork(network = Wash.reaches2,root = Wash.root2)
Wash.edges<-st_as_sf(activate(Wash.reaches3,"edges"))

# It's all habitat with this one

Wash.effort<-AssignEffort(shape = Wash.reaches3,surveys = Wash.surveys,key = "header_id")
Wash.counts<-AssignCounts(shape = Wash.reaches3,surveys = Wash.surveys,effort = Wash.effort,
                         survey.counts = "St_TR",geodata = redds.observed,geodata.counts = "redd_count",
                         geodata.coords = c("redd_longitude","redd_latitude"),geodata.crs = "wgs84",
                         key = "header_id")
Wash.data<-FormatCounts(countdata = Wash.counts,effort = Wash.effort,shape = Wash.reaches3,
                       merge = T,key = "header_id")
names(Wash.data)[names(Wash.data)=="Count"]<-"Redds"


st_write(st_transform(st_as_sf(activate(Wash.basin,"edges")),"wgs84"),
         dsn = paste0(filepath,"Washougal_River/Washougal_River_background.shp"),append=F)

###################################################################################
###################################################################################
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_VASTutility.R")
library(tinyVAST)

# Read in some data
Wash.vast<-ConstructStreamVAST(countdata = Wash.data,
                               reachdata =  st_transform(Wash.edges,"wgs84"),
                               surveydata =  st_transform(Wash.surveys,"wgs84"),
                               countname = "Redds")

# Note discrepancy in "Day" between time table and vastdata; ought to fix
Wash.vast<-SetTemporalFrame(streamvast=Wash.vast,Time = "Year",
                            startdate = paste0(startyear,"-01-01"),
                            enddate = paste0(endyear,"-06-30"),
                            season=c(1,1,6,30),padyear = T,padhabitat=T)

Wash.vast$vastmodel<- tinyVAST( data = Wash.vast$vastdata,
                formula = Redds ~ 1 + s(Statday) + s(Year,bs="ps",m=1)+ offset(log(Effort)),
                spatial_domain = Wash.vast$vastnetwork,
                space_columns = c("Lon","Lat"),
                variable_column = "Species",
                time_column = "Year",
                distribution_column = "Dist",
                space_term="",
                spacetime_term = "",
                family=poisson(),
                control = tinyVASTcontrol(getJointPrecision = TRUE))

Wash.vast$vastmodel$sdrep

newdata<-MakePredictionData(Wash.vast)
Wash.vast<-VASTpreds(streamvast = Wash.vast,newdata = newdata,makeauc = T,nsims = 500)
Wash.vast$stats

plotPredictionMap(streamvast = Wash.vast,mapvar = "pred_Density_SE2")

###############################################################################
###############################################################################
#Survival section
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Survival_Functions.R")
library(INLA)

SOS.escape<-data.frame(Year=2007:2023,
                       Escapement=c(632,732,418,232,204,306,678,388,648,636,602,
                                    438,130,258,424,370,372))

# drop 2020 because of obvious irregularities
survival.surveys<-Wash.vast$surveydata[Wash.vast$surveydata$Year!=2020 &
                                         Wash.vast$surveydata$St_redds!="Tally Only",]
Wash.vast2<-Wash.vast
Wash.vast2$surveydata<-survival.surveys

Wash.redd.data<-MakeReddSurvival(streamvast = Wash.vast2,redds = redds,redd.ids = "redd_name_txt",
                            redd.coords = c("redd_longitude","redd_latitude"),
                            redd.crs = "wgs84",redd.status = "redd_status",survey.tol = 250)
Wash.mat<-AdjacencyMatrix(Wash.vast$reachdata)
Wash.redd.data<-Wash.redd.data[Wash.redd.data$complete,]
missing.years<-Wash.vast$timetable$Year[Wash.vast$timetable$Year%in%Wash.redd.data$Year==F]
missing.dat<-Wash.redd.data[1:length(missing.years),]
missing.dat[,]<-NA
missing.dat$Year<-missing.years
Wash.redd.data<-rbind(missing.dat,Wash.redd.data)

Wash.inla.surv<-inla.surv(time=Wash.redd.data$min.duration/30,event=rep(3,nrow(Wash.redd.data)),
                          time2 = Wash.redd.data$max.duration/30)
Wash.inla<-inla(Wash.inla.surv~f(Year,model="rw1")+f(Reach,model="besag",graph = Wash.mat),
                data=Wash.redd.data,family="gamma.surv",control.compute = list(waic=T,config = TRUE))
summary(Wash.inla)

Wash.vast<-SurvivalTable(model = Wash.inla,nsims=500,extrayears = 2020,
                         streamvast = Wash.vast,mult=30)
Wash.vast<-MakeEscapement(streamvast = Wash.vast,mult=1.62)

plotEscapement(streamvast = Wash.vast,obs.escape = SOS.escape,ribbons = 50)

saveRDS(object = Wash.vast,file = paste0(filepath,"Washougal_River/Washougal_River_vastmodel_paper.rds"))
# Wash.vast<-readRDS(paste0(filepath,"Washougal_River/Washougal_River_vastmodel_paper.rds"))
###############################################################################
# Cross Validation

cv.out<-StreamVASTCV(streamvast = Wash.vast,redd.data = Wash.redd.data)
saveRDS(cv.out,file = paste0(filepath,"Washougal_River/cvdata.rds"))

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
Wash.background<-st_transform(st_as_sf(activate(Wash.basin,"edges")),"wgs84")
Wash.box<-basemapR::expand_bbox(bbox = st_bbox(Wash.vast$reachdata),X = -1000,
                               Y=1000,X2=-1200,Y2=1700)
Wash.basemap<-base_map(bbox = Wash.box,basemap = "positron",increase_zoom = 4,
                      API = APIkey)

reach.surv.dat<-aggregate(Wash.vast$survivaltable$ExpLife,by=list(Reach=Wash.vast$survivaltable$Reach),FUN=median)

surv.map<-ggplot()+Wash.basemap+
  geom_sf(data=Wash.background,col="#005BAC",alpha=.25)+
  geom_sf(data=Wash.vast$reachdata,col=1,lwd=2)+
  geom_sf(data=cbind(Wash.vast$reachdata,reach.surv.dat$x),aes(col=reach.surv.dat.x),linewidth=1.2)+
  coord_sf(xlim = Wash.box[c(1,3)],ylim = Wash.box[c(2,4)],expand=F)+
  theme_bw()+scale_color_viridis("Days",option = "plasma")+
  theme(legend.position = c(.01,.99),legend.justification = c(0,1))+
  annotation_scale(style="bar",bar_cols=1,height=unit(.15,"cm"),width_hint=.075)

png(filename= paste0(filepath,"Washougal_River/Supplemental_20.png"),width = 6,height = 6,units = "in",res = 300)
print(surv.map)
dev.off()

# Supplemental 2
orig.eval<-subset(Wash.vast$eval,Original)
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
qq.plot<-DharmaQQplot(Wash.vast)+
  geom_label(data=qq.label,aes(x=x,y=y,label=label),vjust=1,hjust=1)

dharm.label2<-data.frame(x=1,y=1,label="C")
dharm<-Dharmaplot(Wash.vast,.15,alpha = .25)+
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

png(filename= paste0(filepath,"Washougal_River/Supplemental_21.png"),width = 8,height = 8,units = "in",res = 300)
gridExtra::grid.arrange(grobs=list(res,qq.plot,dharm,cv.escape),ncol=2,nrow=2)
dev.off()


