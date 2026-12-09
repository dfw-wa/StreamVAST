# R5 streamprep
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_shapeprep.R")
source("C:/Users/harj3477/Jeremy Documents/R materials/Functions_NHD.R")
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
redds<-subset(redds,management_basin=="Elochoman, Skamokawa")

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
surveys<-subset(surveys,management_basin=="Elochoman, Skamokawa")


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
########################################################################################
Eloch.frame<-st_cast(frames2[frames2$R5_Frames_Name=="ElochSka",],"LINESTRING")

# We will use a point just downstream of "Harlow" Creek
Eloch.root0<-st_transform(PointSetup(point = c(-123.563,46.257),crs ="wgs84" ),crs=2286)
Eloch.basin<-ExtractBasin(shape = R5hydro,root = Eloch.root0,attach.data = F,
                              basins = c("Elochoman River","Jim Crow Creek","Skamokawa Creek"))

# Let's make the root a bit more precise
Eloch.basin2<-RootNetwork(Eloch.basin,root = Eloch.root0)
Eloch.root<-LocateRoot(Eloch.basin2)

Eloch.surveys<-MakeSurveyTracks(shape = Eloch.basin2,
                                surveys = surveys,surveys.crs = "wgs84",
                                survey.coords = c("upper_lon","upper_lat","lower_lon","lower_lat"))

# There are some suspicious surveys in January, sort of like someone forgot to switch to Coho, or maybe these are hatchery fish
table(Eloch.surveys$St_TR[Eloch.surveys$Mon==1])
Eloch.surveys[Eloch.surveys$Mon==1 & Eloch.surveys$St_TR>0,]

#Either way, we're going to remove the coho surveys
Eloch.surveys2<-Eloch.surveys[-which(Eloch.surveys$Mon==1 & Eloch.surveys$St_redds=="Tally Only"),]

# Remove tally surveys for pruning purposes
Eloch.surveys3<-Eloch.surveys2[Eloch.surveys2$St_redds!="Tally Only",]

Eloch.basin3<-PruneNetwork(network = Eloch.basin2,root=Eloch.root,
                               match = rbind(st_as_sf(st_geometry(Eloch.frame)),
                                             st_as_sf(st_geometry(Eloch.surveys3))))
Eloch.basin4<-AttachData(Eloch.basin3,refshape = R5hydro,fields = "STRM_NAME")
Eloch.basin5<-SimplifyNetwork(Eloch.basin4,root = Eloch.root,preserve = "Columbia River")
Eloch.basin6<-AttachData(Eloch.basin5,refshape = R5hydro,fields = "STRM_NAME")
Eloch.basin7<-SimplifyNetwork(Eloch.basin6,root = Eloch.root,preserve = "Elochoman River")

Eloch.basin7.edges<-st_as_sf(activate(Eloch.basin7,"edges"))
bad.pt<-which.min(st_distance(Eloch.basin7.edges,
                              st_transform(PointSetup(c(-123.408642,46.245983),"wgs84"),2286)))
Eloch.basin8<-as_sfnetwork(Eloch.basin7.edges[-bad.pt,])
Eloch.basin9<-AttachData(shape = Eloch.basin8,refshape = R5hydro,fields = "STRM_NAME")

plot(Eloch.basin9)
plot(Eloch.frame$Shape,col=2,add=T)
plot(Eloch.surveys3$geometry,add=T,col=3)

Eloch.basin9.edges<-st_as_sf(activate(Eloch.basin9,"edges"))
# Select the habitat a little more aggressively
bad.hab1<-which(Eloch.basin9.edges$STRM_NAME=="Columbia River")

bad.pts2<-st_transform(PointSetup(data.frame(lon=c(-123.456544,-123.458703,-123.448626,-123.398283),
                                             lat=c(46.268366,46.272699,46.268433,46.228536)),
                                  "wgs84"),2286)
bad.hab2<-st_nearest_feature(bad.pts2,Eloch.basin9.edges)

hab<-rep(T,nrow(st_as_sf(activate(Eloch.basin9,"edges"))))
hab[c(bad.hab1,bad.hab2)]<-F

Eloch.reaches<-AssignReaches(network = Eloch.basin9,targetsize = 6560,
                             habitat = hab)
Eloch.reaches2<-CheckNetwork(network = Eloch.reaches,root = Eloch.root)
Eloch.edges<-st_as_sf(activate(Eloch.reaches2,"edges"))

plot(Eloch.edges[,"habitat"])

Eloch.effort<-AssignEffort(shape = Eloch.reaches2,surveys = Eloch.surveys3,key = "header_id")
Eloch.counts<-AssignCounts(shape = Eloch.reaches2,surveys = Eloch.surveys3,effort = Eloch.effort,
                         survey.counts = "St_TR",geodata = redds.observed,geodata.counts = "redd_count",
                         geodata.coords = c("redd_longitude","redd_latitude"),geodata.crs = "wgs84",
                         key = "header_id")
Eloch.data<-FormatCounts(countdata = Eloch.counts,effort = Eloch.effort,shape = Eloch.reaches2,
                       merge = T,key = "header_id")
names(Eloch.data)[names(Eloch.data)=="Count"]<-"Redds"

st_write(st_as_sf(activate(Eloch.basin,"edges")),append=F,
         dsn=paste0(filepath,"Elochoman_River/Elochoman_River_background.shp"))

##################################################################################
##################################################################################
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_VASTutility.R")

library(tinyVAST)

startyear<-2007
endyear<-2024

# Read in some data
Eloch.vast<-ConstructStreamVAST(countdata = Eloch.data,
                                reachdata = st_transform(Eloch.edges,"wgs84"),
                                surveydata = st_transform(Eloch.surveys3,"wgs84"),
                                countname = "Redds")


# Note discrepancy in "Day" between time table and vastdata; ought to fix
Eloch.vast<-SetTemporalFrame(streamvast=Eloch.vast,Time = "Year",startdate = paste0(startyear,"-01-01"),
                             enddate = paste0(endyear,"-06-30"),season=c(1,1,6,30),
                             padyear = T,padhabitat=T)

Eloch.vast$vastmodel<- tinyVAST( data = Eloch.vast$vastdata,
                formula = Redds ~ 1 + s(Statday) + s(Year,bs="ps",m=1) + offset(log(Effort)),
                spatial_domain = Eloch.vast$vastnetwork,
                space_columns = c("Lon","Lat"),
                variable_column = "Species",
                time_column = "Year",
                distribution_column = "Dist",
                space_term="",
                spacetime_term = "Redds -> Redds, 1, rho",
                family=poisson(),
                control = tinyVASTcontrol(getJointPrecision = TRUE))

newdata<-MakePredictionData(Eloch.vast)

# Generate Predictions
Eloch.vast<-VASTpreds(streamvast = Eloch.vast,newdata = newdata,makeauc = T,nsims = 500)
Eloch.vast$stats

plotPredictionMap(streamvast = Eloch.vast,mapvar = "pred_Density_SE2")
################################################################################
################################################################################
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Survival_Functions.R")
library(INLA)

SOS.escape<-data.frame(Year=2007:2024,
                       Escapement=c(490,666,222,534,442,378,784,502,1244,754,540,
                                    432,586,370,378,606,342,675))
# drop 2020 because of obvious irregularities
survival.surveys<-Eloch.vast$surveydata[Eloch.vast$surveydata$Year!=2020 &
                                          Eloch.vast$surveydata$St_redds!="Tally Only",]
Eloch.vast2<-Eloch.vast
Eloch.vast2$surveydata<-survival.surveys


E.data<-MakeReddSurvival(streamvast = Eloch.vast2,redds = redds,redd.ids = "redd_name_txt",
                         redd.coords = c("redd_longitude","redd_latitude"),
                         redd.crs = "wgs84",redd.status = "redd_status",survey.tol = 250)
# Use only complete cases for survival calculation
E.redd.data<-E.data[E.data$complete,]
E.redd.data<-E.redd.data[c(1,1:nrow(E.redd.data)),]
E.redd.data$Year[1]<-2020
E.redd.data$min.duration[1]<-NA
E.redd.data$max.duration[1]<-NA

E.mat<-AdjacencyMatrix(Eloch.vast$reachdata)
table(E.redd.data[,c("Year","Reach")])

E.inla.surv<-inla.surv(time=E.redd.data$min.duration/30,event=rep(3,nrow(E.redd.data)),time2 = E.redd.data$max.duration/30)
E.inla<-inla(E.inla.surv~f(Year,model="rw1")+f(Reach,model="besag",graph = E.mat),
             data=E.redd.data,family="gamma.surv",control.compute = list(waic=T,config=T))

Eloch.vast<-SurvivalTable(model = E.inla,nsims=500,extrayears = 2020,
                          streamvast = Eloch.vast,mult=30)
Eloch.vast<-MakeEscapement(streamvast = Eloch.vast,mult=1.62)

plotEscapement(streamvast = Eloch.vast,ribbons = 50,obs.escape = SOS.escape)

saveRDS(object = Eloch.vast,file = paste0(filepath,"Elochoman_River/Elochoman_River_vastmodel_paper.rds"))
###############################################################################
# Cross Validation

cv.out<-StreamVASTCV(streamvast = Eloch.vast,redd.data = E.redd.data)
saveRDS(cv.out,file = paste0(filepath,"Elochoman_River/cvdata.rds"))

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
Eloch.background<-st_transform(st_as_sf(activate(Eloch.basin,"edges")),"wgs84")
Eloch.box<-basemapR::expand_bbox(bbox = st_bbox(Eloch.vast$reachdata),X = -1000,
                               Y=1000,X2=-1200,Y2=1700)
Eloch.basemap<-base_map(bbox = Eloch.box,basemap = "positron",increase_zoom = 4,
                      API = APIkey)

reach.surv.dat<-aggregate(Eloch.vast$survivaltable$ExpLife,by=list(Reach=Eloch.vast$survivaltable$Reach),FUN=median)

surv.map<-ggplot()+Eloch.basemap+
  geom_sf(data=Eloch.background,col="#005BAC",alpha=.25)+
  geom_sf(data=Eloch.vast$reachdata,col=1,lwd=2)+
  geom_sf(data=cbind(Eloch.vast$reachdata,reach.surv.dat$x),aes(col=reach.surv.dat.x),linewidth=1.2)+
  coord_sf(xlim = Eloch.box[c(1,3)],ylim = Eloch.box[c(2,4)],expand=F)+
  theme_bw()+scale_color_viridis("Days",option = "plasma")+
  theme(legend.position = c(.01,.99),legend.justification = c(0,1))+
  annotation_scale(style="bar",bar_cols=1,height=unit(.15,"cm"),width_hint=.075)

png(filename= paste0(filepath,"Elochoman_River/Supplemental_5.png"),width = 6,height = 4,units = "in",res = 300)
print(surv.map)
dev.off()

# Supplemental 2
orig.eval<-subset(Eloch.vast$eval,Original)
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
qq.plot<-DharmaQQplot(Eloch.vast)+
  geom_label(data=qq.label,aes(x=x,y=y,label=label),vjust=1,hjust=1)

dharm.label2<-data.frame(x=1,y=1,label="C")
dharm<-Dharmaplot(Eloch.vast,.15,alpha = .25)+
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

png(filename= paste0(filepath,"Elochoman_River/Supplemental_6.png"),width = 8,height = 8,units = "in",res = 300)
gridExtra::grid.arrange(grobs=list(res,qq.plot,dharm,cv.escape),ncol=2,nrow=2)
dev.off()
