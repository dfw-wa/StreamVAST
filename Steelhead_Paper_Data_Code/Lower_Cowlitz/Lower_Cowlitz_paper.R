# R5 streamprep
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_shapeprep.R")
library(sf)
library(sfnetworks)
library(ggplot2)

filepath<-"C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/"

startyear<-2013
endyear<-2024

redds<-read.csv(paste0(filepath,"All_tws_steelhead_redds.csv"))
redds$day<-as.integer(strftime(x = strptime(x=redds$survey_date,format="%m/%d/%Y"),format="%j"))
redds$Year<-as.integer(strftime(x = strptime(x=redds$survey_date,format="%m/%d/%Y"),format="%Y"))

# prune out all but winter run
redds<-subset(redds,day<=181)
redds<-subset(redds,Year>=startyear & Year<=endyear)

redds<-subset(redds,is.na(redd_longitude)==F)
redds<-subset(redds,management_basin%in%c("Lower Cowlitz","Salmon Creek"))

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
surveys<-subset(surveys,management_basin%in%c("Lower Cowlitz","Salmon Creek"))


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
# Lower Cowlitz

LC.frame<-st_transform(st_cast(frames2[frames2$R5_Frames_Name=="LowerCowlitz_No_Mainstem",],"LINESTRING"),st_crs(R5hydro))

# We'll put the root just a little north of Kelso
Cow.root<-LocateRoot(R5hydro[R5hydro$STRM_NAME=="Cowlitz River",])
LC.root<-st_transform(PointSetup(point = c(-122.914,46.1473),crs = "wgs84"),st_crs(R5hydro))
plot(R5hydro$geometry[which(R5hydro$STRM_NAME=="Cowlitz River")])
plot(LC.root,add=T,pch=16)

# We'll use limits to restrict what gets extracted
limits<-st_transform(PointSetup(point = data.frame(x=c(-122.590,-122.921),y=c(46.503,46.130)),crs = "wgs84"),st_crs(R5hydro))
LC.basin<-ExtractBasin(shape = R5hydro,root = Cow.root,attach.data = F,upper=limits[1,],
                         basins = "Cowlitz River",exclude = c("Coweeman River","Toutle River","Columbia River"))
LC.basin<-RootNetwork(network = LC.basin,root = LC.root,tolerance = 0)
LC.root<-LocateRoot(LC.basin) # update the root
plot(LC.basin)
plot(LC.frame,add=T,col=2,lwd=2)
plot(LC.root,add=T,col=2)

# This one runs quite slowly
LC.surveys<-MakeSurveyTracks(shape = st_as_sf(activate(LC.basin,"edges")),surveys = surveys,
                               survey.coords = c("upper_lon","upper_lat","lower_lon","lower_lat"),
                             surveys.crs = "wgs84")
LC.surveys2<-LC.surveys[LC.surveys$St_redds!="Tally Only",]

# Takes a couple steps to simplify
LC.basin2<-PruneNetwork(network = LC.basin,root=LC.root,
                               match = rbind(st_as_sf(st_geometry(LC.frame)),
                                             st_as_sf(st_geometry(LC.surveys2))))
LC.basin3<-SimplifyNetwork(LC.basin2,root = LC.root)
LC.basin4<-AttachData(shape = LC.basin3,refshape=R5hydro,fields = "STRM_NAME")

#Looks good

# Mainstem Cowlitz is not habitat
badhab<-which(as.data.frame(activate(LC.basin4,"edges"))$STRM_NAME=="Cowlitz River")
hab<-rep(T,nrow(as.data.frame(activate(LC.basin4,"edges"))))
hab[badhab]<-F

LC.reaches<-AssignReaches(network = LC.basin4,targetsize = 6560,habitat = hab)
LC.reaches2<-CheckNetwork(network = LC.reaches,root = LC.root)
LC.edges<-st_as_sf(activate(LC.reaches2,"edges"))

LC.edges$STRM_NAME[which(LC.edges$STRM_NAME=="Cowlitz River*Mill Creek")]<-"Mill Creek"

LC.effort<-AssignEffort(shape = LC.reaches2,surveys = LC.surveys,key = "header_id")
LC.counts<-AssignCounts(shape = LC.reaches2,surveys = LC.surveys,effort = LC.effort,
                         survey.counts = "St_TR",geodata = redds.observed,geodata.counts = "redd_count",
                         geodata.coords = c("redd_longitude","redd_latitude"),geodata.crs = "wgs84",
                         key = "header_id")
LC.data<-FormatCounts(countdata = LC.counts,effort = LC.effort,shape = LC.reaches2,
                       merge = T,key = "header_id")
names(LC.data)[names(LC.data)=="Count"]<-"Redds"

st_write(st_transform(st_as_sf(activate(LC.basin,"edges")),"wgs84"),
         dsn = paste0(filepath,"Lower_Cowlitz/Lower_Cowlitz_background.shp"),append=F)

###################################################################################
###################################################################################
###################################################################################

source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_VASTutility.R")
library(tinyVAST)

LC.vast<-ConstructStreamVAST(countdata = LC.data,
                             reachdata = st_transform(LC.edges,"wgs84"),
                             surveydata = st_transform(LC.surveys,"Wgs84"),
                             countname = "Redds")
table(LC.vast$countdata$Year)

# Note discrepancy in "Day" between time table and vastdata; ought to fix
LC.vast<-SetTemporalFrame(streamvast=LC.vast,Time = "Year",startdate = paste0(startyear,"-01-01"),
                          enddate = paste0(endyear,"-06-30"),padyear = T,padhabitat=T)

LC.vast$vastmodel<- tinyVAST( data = LC.vast$vastdata,
                formula = Redds ~ 1 + s(Statday)  + s(Year,bs="ps",m=1) + offset(log(Effort)),
                spatial_domain = LC.vast$vastnetwork,
                space_columns = c("Lon","Lat"),
                variable_column = "Species",
                time_column = "Year",
                distribution_column = "Dist",
                space_term ="",
                spacetime_term = "",
                family=poisson(),
                control = tinyVASTcontrol(getJointPrecision = TRUE))


# basic checks
LC.vast$vastmodel$sdrep

# Generate Predictions
LC.vast<-VASTpreds(streamvast = LC.vast,makeauc = T,nsims = 500)
LC.vast$stats

plotPredictionMap(streamvast = LC.vast,mapvar = "pred_Density_SE2")

###############################################################################
###############################################################################
#Survival section
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Survival_Functions.R")
library(INLA)

SOS.escape<-data.frame(Year=2013:2024,
                       Escapement=c(558,632,774,979,697,537,333,416,149,624,NA,NA))

LC.box<-st_bbox(st_transform(LC.vast$reachdata,crs="wgs84"))

survival.surveys<-LC.vast$surveydata[LC.vast$surveydata$Year!=2020 &
                                       LC.vast$surveydata$St_redds!="Tally Only",]
LC.vast2<-LC.vast
LC.vast2$surveydata<-survival.surveys

LC.redd.data<-MakeReddSurvival(streamvast = LC.vast2,redds = redds,redd.ids = "redd_name_txt",
                          redd.coords = c("redd_longitude","redd_latitude"),
                          redd.crs = "wgs84",redd.status = "redd_status",survey.tol = 250)
LC.mat<-AdjacencyMatrix(LC.vast$reachdata)
table(LC.redd.data[,c("Year","Reach")])
LC.redd.data<-LC.redd.data[LC.redd.data$complete,]
# Add in missing years for INLA prediction
missing.years<-LC.vast$timetable$Year[LC.vast$timetable$Year%in%LC.redd.data$Year==F]
missing.dat<-LC.redd.data[1:length(missing.years),]
missing.dat[,]<-NA
missing.dat$Year<-missing.years
LC.redd.data<-rbind(missing.dat,LC.redd.data)


LC.inla.surv<-inla.surv(time=LC.redd.data$min.duration/30,event=rep(3,nrow(LC.redd.data)),
                        time2 = LC.redd.data$max.duration/30)
LC.inla<-inla(LC.inla.surv~f(Year,model="rw1")+f(Reach,model="besag",graph = LC.mat),
              data=LC.redd.data,family="gamma.surv",control.compute = list(waic=T,config=T))
summary(LC.inla)

LC.vast<-SurvivalTable(model = LC.inla,nsims=500,
                       streamvast = LC.vast,mult=30)
LC.vast<-MakeEscapement(streamvast = LC.vast,mult=1.62)

plotEscapement(streamvast = LC.vast,obs.escape = SOS.escape,ribbons = 50)

saveRDS(object = LC.vast,file = paste0(filepath,"Lower_Cowlitz/Lower_Cowlitz_vastmodel_paper.rds"))
# LC.vast<-readRDS(paste0(filepath,"Lower_Cowlitz/Lower_Cowlitz_vastmodel_paper.rds"))
###############################################################################
# Cross Validation

cv.out<-StreamVASTCV(streamvast = LC.vast,redd.data = LC.redd.data)
saveRDS(cv.out,file = paste0(filepath,"Lower_Cowlitz/cvdata.rds"))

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
LC.background<-st_transform(st_as_sf(activate(LC.basin,"edges")),"wgs84")
LC.box<-basemapR::expand_bbox(bbox = st_bbox(LC.vast$reachdata),X = -1000,
                               Y=1000,X2=-1200,Y2=1700)
LC.basemap<-base_map(bbox = LC.box,basemap = "positron",increase_zoom = 4,
                      API = APIkey)

reach.surv.dat<-aggregate(LC.vast$survivaltable$ExpLife,by=list(Reach=LC.vast$survivaltable$Reach),FUN=median)

surv.map<-ggplot()+LC.basemap+
  geom_sf(data=LC.background,col="#005BAC",alpha=.25)+
  geom_sf(data=LC.vast$reachdata,col=1,lwd=2)+
  geom_sf(data=cbind(LC.vast$reachdata,reach.surv.dat$x),aes(col=reach.surv.dat.x),linewidth=1.2)+
  coord_sf(xlim = LC.box[c(1,3)],ylim = LC.box[c(2,4)],expand=F)+
  theme_bw()+scale_color_viridis("Days",option = "plasma")+
  theme(legend.position = c(.99,.01),legend.justification = c(1,0))+
  annotation_scale(style="bar",bar_cols=1,height=unit(.15,"cm"),width_hint=.075)

png(filename= paste0(filepath,"Lower_Cowlitz/Supplemental_11.png"),width = 6,height = 6,units = "in",res = 300)
print(surv.map)
dev.off()

# Supplemental 2
orig.eval<-subset(LC.vast$eval,Original)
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
qq.plot<-DharmaQQplot(LC.vast)+
  geom_label(data=qq.label,aes(x=x,y=y,label=label),vjust=1,hjust=1)

dharm.label2<-data.frame(x=1,y=1,label="C")
dharm<-Dharmaplot(LC.vast,.15,alpha = .25)+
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

png(filename= paste0(filepath,"Lower_Cowlitz/Supplemental_12.png"),width = 8,height = 8,units = "in",res = 300)
gridExtra::grid.arrange(grobs=list(res,qq.plot,dharm,cv.escape),ncol=2,nrow=2)
dev.off()
