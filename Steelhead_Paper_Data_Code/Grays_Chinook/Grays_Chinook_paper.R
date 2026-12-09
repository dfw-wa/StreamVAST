# Data prep for East Fork Lewis River
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_shapeprep.R")

library(sf)
library(sfnetworks)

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
redds<-subset(redds,management_basin=="Grays, Chinook")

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
surveys<-subset(surveys,management_basin=="Grays, Chinook")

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

frames<-st_read(paste0(filepath,"Sthd_Frames_And_Pops.gdb/a0000000a.gdbtable"))
frames2<-st_transform(frames,crs=2286)
sort(frames$R5_Frames_Name)

##################################################################################
##################################################################################
#Grays Chinook
GC.frame<-st_cast(frames2[frames2$R5_Frames_Name=="GraysChinook",],"LINESTRING")

# We will start with a basic extraction and then add in additional elements later
Columbia.root<-LocateRoot(network = R5hydro[which(R5hydro$STRM_NAME=="Columbia River"),])
GC.basin<-ExtractBasin(shape = R5hydro,root = Columbia.root,attach.data = F,extract.inner = T,
                       basins = c("Grays River", "Chinook River","Wallacut River","Crooked Creek",
                                  "Deep River","Sisson Creek"))
plot(GC.basin)
plot(GC.frame$Shape,add=T,col=2)
GC.edges0<-st_as_sf(activate(GC.basin,"edges"))

# now we will try to make a polygon and add it into the extracted network
Col.poly0<-st_zm(st_read(dsn = paste0(filepath,"NHDPLUS_H_1708_HU4_GDB.gdb"), layer = "NHDArea"))
Col.poly<-st_transform(Col.poly0,crs=2286)
Col.poly2<-Col.poly[which(is.na(Col.poly$GNIS_Name)),]   #Removes the ocean
Col.poly3<-Col.poly2[which.max(st_area(Col.poly2)),]     # Grabs the estuary, which happens to be largest
plot(Col.poly3$Shape)

Col.poly.line<-st_cast(st_cast(Col.poly3,"MULTILINESTRING"),"LINESTRING")
main<-Col.poly.line[which.max(st_length(Col.poly.line)),]
#main.buffer<-st_buffer(x = main,dist = unit(100*12,units = "in"))
main.buffer<-st_buffer(x = main,dist = 330) # approx. 100 m

buffer.lines<-st_cast(st_cast(main.buffer,"MULTILINESTRING"),"LINESTRING")
plot(buffer.lines$Shape,col=1:6)
good.buffer<-buffer.lines[2,]

plot(GC.basin)
plot(good.buffer$Shape,add=T,col=2)

GC.basin2<-Makesfnetwork(shape=c(st_geometry(activate(GC.basin,"edges")),st_geometry(good.buffer)),
                         attach.data = F,simple = F)
GC.basin3<-AttachData(shape = GC.basin2,refshape = R5hydro,fields = "STRM_NAME")
plot(GC.basin3)
# Now we have something that ought to behave like a proper network
GC.basin4<-RootNetwork(GC.basin3,root = c(-124.025,46.303),root.crs = "wgs84",tolerance = 0)
New.root<-LocateRoot(GC.basin4)

GC.basin5<-ExtractBasin(shape = GC.basin4,root = New.root,
                        basins = c("Grays River", "Chinook River","Wallacut River","Crooked Creek",
                                   "Deep River","Sisson Creek"),attach.data = F,
                        exclude = "Columbia River",extract.inner = T)

#Remove the excess outline, conveniently, it is the longest segment
GC.basin5.edges<-st_as_sf(activate(GC.basin5,"edges"))
GC.basin6.edges<-GC.basin5.edges[-which.max(st_length(GC.basin5.edges)),]
GC.basin6<-as_sfnetwork(GC.basin6.edges)
plot(GC.basin6)

GC.surveys<-MakeSurveyTracks(shape = GC.basin6,surveys = surveys,surveys.crs = "wgs84",
                             survey.coords = c("upper_lon","upper_lat","lower_lon","lower_lat"))

plot(GC.basin6)
plot(GC.surveys$geometry,add=T,col=3)
plot(GC.frame$Shape,add=T,col=2)
# The basin background is not as nice as I usually like it

GC.surveys2<-GC.surveys[GC.surveys$St_redds!="Tally Only",]
GC.basin7<-PruneNetwork(network = GC.basin6,root=New.root,
                        match = rbind(st_as_sf(st_geometry(GC.frame)),
                                      st_as_sf(st_geometry(GC.surveys2))))

# Let's simplify and then manually prune a few of the last bits
GC.basin8<-SimplifyNetwork(network = GC.basin7,root = New.root)
GC.basin8.edges<-st_as_sf(activate(GC.basin8,"edges"))

# Complex system with many sections to exclude
bad.points.dat<-data.frame(lon=c(-123.8913,-123.6782,-123.6326,-123.7105,-123.6968,-123.5424),
                           lat=c(46.2429,46.28396,46.29899,46.34213,46.33284,46.37528))
bad.points<-st_transform(PointSetup(bad.points.dat,"wgs84"),2286)
bad.segs<-st_nearest_feature(bad.points,GC.basin8.edges)

plot(GC.basin8.edges$x)
plot(GC.basin8.edges$x[bad.segs],col=2,add=T)

# looks ok
GC.basin9<-Makesfnetwork(GC.basin8.edges[-bad.segs,])
plot(GC.basin9)

GC.basin10<-SimplifyNetwork(GC.basin9,root = New.root)

#Designating the habitat for this system will be a nightmare, so do it in steps
Chin.tide<-st_transform(PointSetup(c(-123.930,46.270),"wgs84"),crs=2286)
Crooked.tide<-st_transform(PointSetup(c(-123.675,46.295),"wgs84"),crs=2286)
# Wallacut, Sisson, and Deep, we will use the first node in each, so no need to add

GC.basin11<-AddFeatures(GC.basin10,nodes = rbind(Chin.tide,Crooked.tide),tolerance2 = 0)
GC.basin11.edges<-st_as_sf(activate(GC.basin11,"edges"))

# Need another set of points to designate non-habitat
bad.hab.dat<-data.frame(lon=c(-123.8467,-124.0241,-123.9909,-124.0152,-123.9566,-123.9336,-123.7142,-123.7018,
                              -123.6870,-123.7013,-123.6737,-123.6547,-123.6352,-123.6180,-123.6169),
                        lat=c(46.25532,46.30803,46.30772,46.31813,46.30188,46.27991,46.29966,46.30106,
                              46.29538,46.31416,46.31338,46.32015,46.33489,46.34004,46.34914))

bad.hab.pts<-st_transform(PointSetup(bad.hab.dat,"wgs84"),2286)

# this will take some work
bad.hab<-st_nearest_feature(bad.hab.pts,GC.basin11.edges)
hab<-rep(T,nrow(GC.basin11.edges))
hab[bad.hab]<-F

GC.reaches<-AssignReaches(network = GC.basin11,targetsize = 6560,habitat = hab)
GC.reaches2<-AttachData(shape = GC.reaches,refshape = R5hydro,fields = "STRM_NAME")
GC.reaches3<-CheckNetwork(GC.reaches2,root = New.root)
GC.edges<-st_as_sf(activate(GC.reaches3,"edges"))
plot(GC.edges[,"habitat"])

# Fix naming on Columbia River
Columbia.dat<-data.frame(lon=c(-124.0241,-123.9909,-123.8467,-123.7142,-123.7018,-123.6870),
                         lat=c(46.30803,46.30772,46.25532,46.29966,46.30106,46.29538))
Columbia.pts<-st_transform(PointSetup(Columbia.dat,"wgs84"),2286)
Columbia.segs<-st_nearest_feature(Columbia.pts,GC.edges)
GC.edges$STRM_NAME[Columbia.segs]<-"Columbia River"

plot(GC.edges$geometry)
plot(GC.edges$geometry[GC.edges$STRM_NAME=="Columbia River"],add=T,col=4)
plot(GC.edges$geometry[GC.edges$STRM_NAME=="Wallacut River"],add=T,col=2)
plot(GC.edges$geometry[GC.edges$STRM_NAME=="Chinook River"],add=T,col=3)
plot(GC.edges$geometry[GC.edges$STRM_NAME=="Deep River"],add=T,col=5)
plot(GC.edges$geometry[GC.edges$STRM_NAME=="Grays River"],add=T,col=6)
plot(GC.edges$geometry[GC.edges$STRM_NAME=="Crooked Creek"],add=T,col=7)
plot(GC.edges$geometry[GC.edges$STRM_NAME=="Sisson Creek"],add=T,col=7)

#looks good.

GC.effort<-AssignEffort(shape = GC.edges,surveys = GC.surveys,key = "header_id")
GC.counts<-AssignCounts(shape = GC.edges,surveys = GC.surveys,effort = GC.effort,
                         survey.counts = "St_TR",geodata = redds.observed,geodata.counts = "redd_count",
                         geodata.coords = c("redd_longitude","redd_latitude"),geodata.crs = "wgs84",
                         key = "header_id")
GC.data<-FormatCounts(countdata = GC.counts,effort = GC.effort,shape = GC.edges,
                       merge = T,key = "header_id")
names(GC.data)[names(GC.data)=="Count"]<-"Redds"
summary(GC.data)

st_write(st_transform(st_as_sf(activate(GC.basin5,"edges")),"wgs84"),dsn = paste0(filepath,"Grays_Chinook/Grays_Chinook_background.shp"),append=F)

###################################################################################
###################################################################################
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_VASTutility.R")

library(tinyVAST)
library(ggplot2)

# Read in some data
GC.vast<-ConstructStreamVAST(countdata = GC.data,
                             reachdata = st_transform(GC.edges,"wgs84"),
                             surveydata = st_transform(GC.surveys,"wgs84"),
                             countname = "Redds")

# Note discrepancy in "Day" between time table and vastdata; ought to fix
GC.vast<-SetTemporalFrame(streamvast=GC.vast,Time = "Year",startdate = paste0(startyear,"-01-01"),
                          enddate = paste0(endyear,"-06-30"),season=c(1,1,6,30),
                          padyear = T,padhabitat=T)

GC.vast$vastmodel<- tinyVAST( data = GC.vast$vastdata,
                formula = Redds ~ 1 + s(Statday) + s(Year,bs="ps",m=1) + offset(log(Effort)),
                spatial_domain = GC.vast$vastnetwork,
                space_columns = c("Lon","Lat"),
                variable_column = "Species",
                time_column = "Year",
                distribution_column = "Dist",
                space_term ="",
                spacetime_term = "Redds -> Redds, 1, rho",
                family=poisson(),
                control = tinyVASTcontrol(getJointPrecision = TRUE))
GC.vast$vastmodel$sdrep

# Make prediction data frame
newdata<-MakePredictionData(GC.vast)
newdata$Reachfac<-as.factor(newdata$Reach)

# Make predictions
GC.vast<-VASTpreds(streamvast = GC.vast,newdata = newdata,makeauc = T,nsims = 500)

plotPredictionMap(streamvast = GC.vast,mapvar = "pred_Density_SE2")

###############################################################################
###############################################################################
#Survival section
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Survival_Functions.R")
library(INLA)

# drop 2020 because of obvious irregularities
survival.surveys<-GC.vast$surveydata[GC.vast$surveydata$Year!=2020 &
                                       GC.vast$surveydata$St_redds!="Tally Only",]
GC.vast2<-GC.vast
GC.vast2$surveydata<-survival.surveys

GC.box<-st_bbox(st_transform(GC.vast$reachdata,crs="wgs84"))

GC.redd.data<-MakeReddSurvival(streamvast = GC.vast2,redds = redds,redd.ids = "redd_name_txt",
                          redd.coords = c("redd_longitude","redd_latitude"),
                          redd.crs = "wgs84",redd.status = "redd_status",survey.tol = 250)
GC.mat<-AdjacencyMatrix(GC.vast2$reachdata)
table(GC.redd.data[,c("Year","Reach")])
GC.redd.data<-GC.redd.data[c(1,1:nrow(GC.redd.data)),]
GC.redd.data$Year[1]<-2020
GC.redd.data$min.duration[1]<-NA
GC.redd.data$max.duration[1]<-NA

# Use only complete cases
GC.redd.data<-GC.redd.data[GC.redd.data$complete,]

GC.inla.surv<-inla.surv(time=GC.redd.data$min.duration/30,event=rep(3,nrow(GC.redd.data)),time2 = GC.redd.data$max.duration/30)
GC.inla<-inla(GC.inla.surv~f(Year,model="rw1")+f(Reach,model="besag",graph = GC.mat),
              data=GC.redd.data,family="gamma.surv",control.compute = list(waic=T,config=T))
summary(GC.inla)

GC.vast<-SurvivalTable(model = GC.inla,nsims=500,
                       streamvast = GC.vast,mult=30)
GC.vast<-MakeEscapement(streamvast = GC.vast,mult=1.62)

plotEscapement(streamvast = GC.vast,ribbons = 50)

saveRDS(object = GC.vast,file = paste0(filepath,"Grays_Chinook/Grays_Chinook_vastmodel_paper.rds"))

###############################################################################
# Cross Validation

cv.out<-StreamVASTCV(streamvast = GC.vast,redd.data = GC.redd.data)
saveRDS(cv.out,file = paste0(filepath,"Grays_Chinook/cvdata.rds"))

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
GC.background<-st_transform(st_as_sf(activate(GC.basin,"edges")),"wgs84")
GC.box<-basemapR::expand_bbox(bbox = st_bbox(GC.vast$reachdata),X = -1000,
                                 Y=1000,X2=-1200,Y2=1700)
GC.basemap<-base_map(bbox = GC.box,basemap = "positron",increase_zoom = 4,
                        API = APIkey)

reach.surv.dat<-aggregate(GC.vast$survivaltable$ExpLife,by=list(Reach=GC.vast$survivaltable$Reach),FUN=median)

surv.map<-ggplot()+GC.basemap+
  geom_sf(data=GC.background,col="#005BAC",alpha=.25)+
  geom_sf(data=GC.vast$reachdata,col=1,lwd=2)+
  geom_sf(data=cbind(GC.vast$reachdata,reach.surv.dat$x),aes(col=reach.surv.dat.x),linewidth=1.2)+
  coord_sf(xlim = GC.box[c(1,3)],ylim = GC.box[c(2,4)],expand=F)+
  theme_bw()+scale_color_viridis("Days",option = "plasma")+
  theme(legend.position = c(.01,.99),legend.justification = c(0,1))+
  annotation_scale(style="bar",bar_cols=1,height=unit(.15,"cm"),width_hint=.075)

png(filename= paste0(filepath,"Grays_Chinook/Supplemental_7.png"),width = 6,height = 4,units = "in",res = 300)
print(surv.map)
dev.off()

# Supplemental 2
orig.eval<-subset(GC.vast$eval,Original)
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
qq.plot<-DharmaQQplot(GC.vast)+
  geom_label(data=qq.label,aes(x=x,y=y,label=label),vjust=1,hjust=1)

dharm.label2<-data.frame(x=1,y=1,label="C")
dharm<-Dharmaplot(GC.vast,.15,alpha = .25)+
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

png(filename= paste0(filepath,"Grays_Chinook/Supplemental_8.png"),width = 8,height = 8,units = "in",res = 300)
gridExtra::grid.arrange(grobs=list(res,qq.plot,dharm,cv.escape),ncol=2,nrow=2)
dev.off()


