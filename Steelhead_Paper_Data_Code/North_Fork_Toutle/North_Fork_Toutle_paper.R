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
redds<-subset(redds,management_basin%in%c("NF Toutle","Green"))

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
surveys<-subset(surveys,management_basin%in%c("NF Toutle","Green"))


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
# North Fork Toutle including Green River

NFTG.frame<-frames2[frames2$R5_Frames_Name%in%c("NFToutle_Blw_SRS_No_Mainstem","Green"),]
NFTG.frame2<-st_cast(NFTG.frame,"LINESTRING") # Fix MULTILINESTRING

# We'll work by taking a spot just a little bit up from the root with the cowlitz
Cow.roots<-FindRoots(shape = R5hydro,mainstem = "Cowlitz River")
Tout.root<-Cow.roots[which(Cow.roots$STRM_NAME=="Toutle River"),]

# THe extract step is pretty smooth, use the coords for the SRS for the upper bound
NFTG.basin<-ExtractBasin(shape = R5hydro,root = Tout.root,attach.data = F,
                        upper=c(-122.5495,46.3638),upper.crs="wgs84",
                       basins = "Toutle River",exclude = "South Fork Toutle River")

NFTG.surveys<-MakeSurveyTracks(shape = st_as_sf(activate(NFTG.basin,"edges")),surveys = surveys,
                               survey.coords = c("upper_lon","upper_lat","lower_lon","lower_lat"),
                               surveys.crs = "wgs84")

NFTG.surveys2<-NFTG.surveys[NFTG.surveys$St_redds!="Tally Only",]

# Takes a couple steps to simplify
NFTG.basin2<-PruneNetwork(network = NFTG.basin,root=Tout.root,
                               match = rbind(st_as_sf(st_geometry(NFTG.frame2)),
                                             st_as_sf(st_geometry(NFTG.surveys2))))

# Move the root up slightly
NFTG.basin3<-RootNetwork(network = NFTG.basin2,
                         root = st_transform(PointSetup(c(-122.731,46.339),"wgs84"),crs=2286))
Tout.root2<-LocateRoot(NFTG.basin3)

NFTG.basin4<-AttachData(shape = NFTG.basin3,refshape=R5hydro,fields = "STRM_NAME")
NFTG.basin5<-SimplifyNetwork(NFTG.basin4,root = Tout.root2,preserve = "Green River")
NFTG.basin6<-AttachData(shape=NFTG.basin5,refshape = R5hydro,fields = "STRM_NAME")
NFTG.basin7<-SimplifyNetwork(NFTG.basin6,root = Tout.root2,preserve = "North Fork Toutle River")

#Manually Remove the one section hanging off the root
NFTG.basin7.edges<-st_as_sf(activate(NFTG.basin7,"edges"))
bad.pt<-st_transform(PointSetup(point = c(-122.765639,46.373914),"wgs84"),2286)

NFTG.basin8<-as_sfnetwork(NFTG.basin7.edges[-st_nearest_feature(bad.pt,NFTG.basin7.edges),])
plot(NFTG.basin8)

# Add the points for silver lake and green river back in
NFTG.basin9<-AddFeatures(network = NFTG.basin8, crs="wgs84",
                          nodes = data.frame(lon=c(-122.812,-122.586),lat=c(46.262,46.371)))
NFTG.basin10<-AttachData(shape = NFTG.basin9,refshape = R5hydro,fields = "STRM_NAME")

plot(NFTG.basin10)
plot(NFTG.frame2$Shape,add=T,col=3)
plot(NFTG.surveys2$geometry,add=T,col=2)

# Let's label Silver Lake, so that we can exclude it
silverlake.dat<-data.frame(lon=c(-122.776641,-122.808859),lat=c(46.298355, 46.277122))
silverlake.pts<-st_transform(PointSetup(silverlake.dat,"wgs84"),2286)


NFTG.edges0<-st_as_sf(activate(NFTG.basin10,"edges"))
NFTG.edges0$STRM_NAME[st_nearest_feature(silverlake.pts,NFTG.edges0)]<-"Silver Lake"

# fix a name
NFTG.edges0$STRM_NAME[which(NFTG.edges0$STRM_NAME=="North Fork Toutle River*Toutle River")]<-"North Fork Toutle River"


hab<-NFTG.edges0$STRM_NAME%in%c("Toutle River","North Fork Toutle River",
                                "Toutle River*North Fork Toutle River","Silver Lake")==F

NFTG.reaches<-AssignReaches(network = NFTG.edges0,targetsize = 6560,habitat = hab)
NFTG.reaches2<-CheckNetwork(network = NFTG.reaches,root = Tout.root2)
NFTG.edges<-st_as_sf(activate(NFTG.reaches2,"edges"))

plot(NFTG.reaches2)
plot(NFTG.edges$geometry[NFTG.edges$habitat==F],add=T,col=2)
plot(Tout.root2,add=T,col=2,pch=16)


NFTG.effort<-AssignEffort(shape = NFTG.reaches2,surveys = NFTG.surveys,key = "header_id")
NFTG.counts<-AssignCounts(shape = NFTG.reaches2,surveys = NFTG.surveys,effort = NFTG.effort,
                         survey.counts = "St_TR",geodata = redds.observed,geodata.counts = "redd_count",
                         geodata.coords = c("redd_longitude","redd_latitude"),geodata.crs = "wgs84",
                         key = "header_id")
NFTG.data<-FormatCounts(countdata = NFTG.counts,effort = NFTG.effort,shape = NFTG.reaches2,
                       merge = T,key = "header_id")
names(NFTG.data)[names(NFTG.data)=="Count"]<-"Redds"
summary(NFTG.data)

st_write(st_transform(st_as_sf(activate(NFTG.basin,"edges")),"wgs84"),dsn = paste0(filepath,"North_Fork_Toutle/North_Fork_Toutle_background.shp"),append=F)

#################################################################################
#################################################################################
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_VASTutility.R")
library(tinyVAST)

# Read in some data
NFT.vast<-ConstructStreamVAST(countdata = NFTG.data,
                              reachdata = st_transform(NFTG.edges,"wgs84"),
                              surveydata = st_transform(NFTG.surveys,"wgs84"),
                              countname = "Redds")

# Note discrepancy in "Day" between time table and vastdata; ought to fix
NFT.vast<-SetTemporalFrame(streamvast=NFT.vast,Time = "Year",
                           startdate = paste0(startyear,"-01-01"),
                           enddate = paste0(endyear,"-06-30"),
                           season=c(1,1,6,30),padyear = T,padhabitat=T)


NFT.vast$vastmodel<- tinyVAST( data = NFT.vast$vastdata,
                formula = Redds ~ 1 + s(Statday) + s(Year,bs="ps",m=1) + offset(log(Effort)),
                spatial_domain = NFT.vast$vastnetwork,
                space_columns = c("Lon","Lat"),
                variable_column = "Species",
                time_column = "Year",
                distribution_column = "Dist",
                space_term="",
                spacetime_term = "Redds -> Redds, 1, rho",
                family=poisson(),
                control = tinyVASTcontrol(getJointPrecision = TRUE))
NFT.vast$vastmodel$sdrep

newdata<-MakePredictionData(NFT.vast)

# Generate Predictions
NFT.vast<-VASTpreds(streamvast = NFT.vast,newdata = newdata,makeauc = T,nsims = 500)
NFT.vast$stats

plotPredictionMap(streamvast = NFT.vast,mapvar = "pred_Density_SE2")

####################################################
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Survival_Functions.R")
library(INLA)

SOS.escape<-data.frame(Year=2007:2023,
                       Escapement=c(570,632,912,510,451,390,478,587,1546,
                                    1142,367,652,214,321,352,555,384))

NFT.box<-st_bbox(st_transform(NFT.vast$reachdata,crs="wgs84"))

survival.surveys<-NFT.vast$surveydata[NFT.vast$surveydata$Year!=2020 &
                                        NFT.vast$surveydata$St_redds!="Tally Only",]
NFT.vast2<-NFT.vast
NFT.vast2$surveydata<-survival.surveys

NFT.redd.data<-MakeReddSurvival(streamvast = NFT.vast2,redds = redds,redd.ids = "redd_name_txt",
                           redd.coords = c("redd_longitude","redd_latitude"),
                           redd.crs = "wgs84",redd.status = "redd_status",survey.tol = 250)
NFT.mat<-AdjacencyMatrix(NFT.vast$reachdata)
NFT.redd.data<-NFT.redd.data[NFT.redd.data$complete,]
missing.years<-NFT.vast$timetable$Year[NFT.vast$timetable$Year%in%NFT.redd.data$Year==F]
missing.dat<-NFT.redd.data[1:length(missing.years),]
missing.dat[,]<-NA
missing.dat$Year<-missing.years
NFT.redd.data<-rbind(missing.dat,NFT.redd.data)

NFT.inla.surv<-inla.surv(time=NFT.redd.data$min.duration/30,event=rep(3,nrow(NFT.redd.data)),
                         time2 = NFT.redd.data$max.duration/30)
NFT.inla<-inla(NFT.inla.surv~f(Year,model="rw1")+f(Reach,model="besag",graph = NFT.mat),
               data=NFT.redd.data,family="gamma.surv",control.compute = list(waic=T,config = TRUE))

NFT.vast<-SurvivalTable(model = NFT.inla,nsims=500,extrayears = 2020,
                        streamvast = NFT.vast,mult=30)
NFT.vast<-MakeEscapement(streamvast = NFT.vast,mult=1.62)

plotEscapement(streamvast = NFT.vast,obs.escape = SOS.escape, ribbons = 50)

saveRDS(object = NFT.vast,file = paste0(filepath,"North_Fork_Toutle/North_Fork_Toutle_vastmodel_paper.rds"))
# NFT.vast<-readRDS(paste0(filepath,"North_Fork_Toutle/North_Fork_Toutle_vastmodel_paper.rds"))
###############################################################################
# Cross Validation

cv.out<-StreamVASTCV(streamvast = NFT.vast,redd.data = NFT.redd.data)
saveRDS(cv.out,file = paste0(filepath,"North_Fork_Toutle/cvdata.rds"))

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
NFT.background<-st_transform(st_as_sf(activate(NFTG.basin,"edges")),"wgs84")
NFT.box<-basemapR::expand_bbox(bbox = st_bbox(NFT.vast$reachdata),X = -1000,
                              Y=1000,X2=-1200,Y2=1700)
NFT.basemap<-base_map(bbox = NFT.box,basemap = "positron",increase_zoom = 4,
                     API = APIkey)

reach.surv.dat<-aggregate(NFT.vast$survivaltable$ExpLife,by=list(Reach=NFT.vast$survivaltable$Reach),FUN=median)

surv.map<-ggplot()+NFT.basemap+
  geom_sf(data=NFT.background,col="#005BAC",alpha=.25)+
  geom_sf(data=NFT.vast$reachdata,col=1,lwd=2)+
  geom_sf(data=cbind(NFT.vast$reachdata,reach.surv.dat$x),aes(col=reach.surv.dat.x),linewidth=1.2)+
  coord_sf(xlim = NFT.box[c(1,3)],ylim = NFT.box[c(2,4)],expand=F)+
  theme_bw()+scale_color_viridis("Days",option = "plasma")+
  theme(legend.position = c(.99,.01),legend.justification = c(1,0),legend.direction = "horizontal")+
  annotation_scale(style="bar",bar_cols=1,height=unit(.15,"cm"),width_hint=.075)

png(filename= paste0(filepath,"North_Fork_Toutle/Supplemental_16.png"),width = 6,height = 4,units = "in",res = 300)
print(surv.map)
dev.off()

# Supplemental 2
orig.eval<-subset(NFT.vast$eval,Original)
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
qq.plot<-DharmaQQplot(NFT.vast)+
  geom_label(data=qq.label,aes(x=x,y=y,label=label),vjust=1,hjust=1)

dharm.label2<-data.frame(x=1,y=1,label="C")
dharm<-Dharmaplot(NFT.vast,.15,alpha = .25)+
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

png(filename= paste0(filepath,"North_Fork_Toutle/Supplemental_17.png"),width = 8,height = 8,units = "in",res = 300)
gridExtra::grid.arrange(grobs=list(res,qq.plot,dharm,cv.escape),ncol=2,nrow=2)
dev.off()

