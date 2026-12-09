# Data prep for East Fork Lewis River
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
redds<-subset(redds,management_basin=="EF Lewis")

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
surveys<-subset(surveys,management_basin=="EF Lewis")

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

# nope, do winter
frames<-st_read(paste0(filepath,"Sthd_Frames_And_Pops.gdb/a0000000a.gdbtable"))
frames2<-st_transform(frames,crs=2286)
sort(frames$R5_Frames_Name)

#################################################################################
# Ok, now find roots for the system you need
Lewisroots<-FindRoots(shape = R5hydro,mainstem = "Lewis River")
EFLewis.root<-na.omit(Lewisroots[Lewisroots$STRM_NAME=="East Fork Lewis River",])
EFLewis.basin<-ExtractBasin(shape = R5hydro,root = EFLewis.root,basins = "East Fork Lewis River")

# remember to use the un-pruned version of the stream map
EFLewis.surveys<-MakeSurveyTracks(shape = EFLewis.basin,surveys = surveys,surveys.crs = "wgs84",
                                  survey.coords = c("lower_lon","lower_lat","upper_lon","upper_lat"))

# We will prune to only the steelhead surveys
EFLewis.surveys2<-EFLewis.surveys[EFLewis.surveys$St_redds!="Tally Only",]

EFL.frame<-st_cast(subset(frames2,R5_Frames_Name=="EFLewis_STWI"),"LINESTRING")
EFLewis.basin2<-PruneNetwork(network = EFLewis.basin,root = EFLewis.root,
                             match = rbind(st_as_sf(st_geometry(EFL.frame)),
                                           st_as_sf(st_geometry(EFLewis.surveys2))))

EFLewis.basin3<-SimplifyNetwork(network = EFLewis.basin2,tolerance = 500)

# Remove two sections of the lower river that were gravel mined and have no spawning habitat
# for steelhead. Basically, the EFL below La Center
bad.segs1<-which(st_intersects(st_as_sf(activate(EFLewis.basin3,"edges")),EFLewis.root,sparse = F))
bad.segs2<-which.min(st_distance(st_as_sf(activate(EFLewis.basin3,"edges")),
                                 st_transform(PointSetup(c(-122.671671,45.859452),"wgs84"),2286)))

bad.segs<-c(bad.segs1,bad.segs2)
good.segs<-rep(T,nrow(st_as_sf(activate(EFLewis.basin3,"edges"))))
good.segs[bad.segs]<-F

# 2000 m
EFLewis.reaches<-AssignReaches(network = EFLewis.basin3,targetsize = 6560,habitat=good.segs)
EFLewis.reaches2<-AttachData(shape = EFLewis.reaches,refshape = R5hydro,fields = c("STRM_NAME"),tolerance = 40)
EFLewis.reaches3<-CheckNetwork(network = EFLewis.reaches2,root=EFLewis.root)

plot(st_as_sf(activate(EFLewis.reaches3,"edges"))[,"habitat"])
plot(EFLewis.reaches3)

EFLewis.effort<-AssignEffort(shape = EFLewis.reaches3,surveys = EFLewis.surveys,key = "header_id")
EFLewis.counts<-AssignCounts(shape = EFLewis.reaches3,surveys = EFLewis.surveys,effort = EFLewis.effort,
                         survey.counts = "St_TR",geodata = redds.observed,geodata.counts = "redd_count",
                         geodata.coords = c("redd_longitude","redd_latitude"),geodata.crs = "wgs84",
                         key = "header_id")
EFLewis.data<-FormatCounts(countdata = EFLewis.counts,effort = EFLewis.effort,shape = EFLewis.reaches3,
                       merge = T,key = "header_id")

EFLewis.data<-subset(EFLewis.data,Effort>=.1)
names(EFLewis.data)[names(EFLewis.data)=="Count"]<-"Redds"

st_write(obj=st_transform(st_as_sf(activate(EFLewis.basin,"edges")),"wgs84"),
         dsn=paste0(filepath,"East_Fork_Lewis/East_Fork_Lewis_background.shp"),append=F)


###################################################################################
###################################################################################
###################################################################################
# Begin modelling
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_VASTutility.R")
library(tinyVAST)

# Read in some data
EFL.vast<-ConstructStreamVAST(countdata = EFLewis.data,
                              reachdata = st_transform(st_as_sf(activate(EFLewis.reaches3,"edges")),"wgs84"),
                              surveydata = st_transform(EFLewis.surveys,"wgs84"),
                              countname = "Redds")

# Note discrepancy in "Day" between time table and vastdata; ought to fix
EFL.vast<-SetTemporalFrame(streamvast=EFL.vast,Time = "Year",startdate = paste0(startyear,"-01-01"),
                           enddate = paste0(endyear,"-06-30"),season=c(1,1,6,30),padyear = T,
                           padhabitat=T)

EFL.vast$vastmodel<- tinyVAST( data = EFL.vast$vastdata,
                               formula = Redds ~ 1 + s(Statday) + s(Year,bs="ps",m=1) + offset(log(Effort)),
                               spatial_domain = EFL.vast$vastnetwork,
                               space_columns = c("Lon","Lat"),
                               variable_column = "Species",
                               time_column = "Year",
                               distribution_column = "Dist",
                               space_term = "",
                               spacetime_term = "Redds -> Redds, 1, rho",
                               family=poisson(),
                               control = tinyVASTcontrol(getJointPrecision = TRUE))
EFL.vast$vastmodel$sdrep


newdata<-MakePredictionData(EFL.vast)
newdata$Reachfac<-as.factor(newdata$Reach)

# Generate Predictions
EFL.vast<-VASTpreds(streamvast = EFL.vast,newdata = newdata,makeauc = T,nsims = 500)
EFL.vast$stats

plotPredictionMap(streamvast = EFL.vast,mapvar = "pred_Density_SE2")

################################################################################
################################################################################
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Survival_Functions.R")
library(INLA)

SOS.escape<-data.frame(Year=2007:2024,
                       Escapement=c(448,548,688,336,308,272,488,414,678,984,746,
                                    538,322,728,604,234,328,NA))


# drop 2020 because of obvious irregularities
survival.surveys<-EFL.vast$surveydata[EFL.vast$surveydata$Year!=2020 &
                                        EFL.vast$surveydata$St_redds!="Tally Only",]
EFL.vast2<-EFL.vast
EFL.vast2$surveydata<-survival.surveys

EFL.box<-st_bbox(st_transform(EFL.vast$reachdata,crs="wgs84"))

EFL.redd.data<-MakeReddSurvival(streamvast = EFL.vast2,redds = redds,redd.ids = "redd_name_txt",
                                redd.coords = c("redd_longitude","redd_latitude"),
                                redd.crs = "wgs84",redd.status = "redd_status",survey.tol = 250)
EFL.redd.data<-EFL.redd.data[EFL.redd.data$complete,]
EFL.redd.data<-EFL.redd.data[c(1,1:nrow(EFL.redd.data)),]
EFL.redd.data$Year[1]<-2020
EFL.redd.data$min.duration[1]<-NA
EFL.redd.data$max.duration[1]<-NA

EFL.mat<-AdjacencyMatrix(EFL.vast$reachdata)

EFL.inla.surv<-inla.surv(time=EFL.redd.data$min.duration/30,event=rep(3,nrow(EFL.redd.data)),
                         time2 = EFL.redd.data$max.duration/30)
EFL.inla<-inla(EFL.inla.surv~f(Year,model="rw1")+f(Reach,model="besag",graph = EFL.mat),
               data=EFL.redd.data,family="gamma.surv",control.compute = list(waic=T,config=T))
summary(EFL.inla)

EFL.vast<-SurvivalTable(model = EFL.inla,nsims=500,streamvast = EFL.vast,mult=30)
EFL.vast<-MakeEscapement(streamvast = EFL.vast,mult=1.62)

plotEscapement(streamvast = EFL.vast,obs.escape = SOS.escape,ribbons=50)

saveRDS(object = EFL.vast,file = paste0(filepath,"East_Fork_Lewis/East_Fork_Lewis_vastmodel_paper.rds"))
# EFL.vast<-readRDS(paste0(filepath,"East_Fork_Lewis/East_Fork_Lewis_vastmodel_paper.rds"))
###############################################################################
# Cross Validation

cv.out<-StreamVASTCV(streamvast = EFL.vast,redd.data = EFL.redd.data)
saveRDS(cv.out,file = paste0(filepath,"East_Fork_Lewis/cvdata.rds"))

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
EFL.background<-st_transform(st_as_sf(activate(EFLewis.basin,"edges")),"wgs84")
EFL.box<-basemapR::expand_bbox(bbox = st_bbox(EFL.vast$reachdata),X = -1000,
                               Y=1000,X2=-1200,Y2=1700)
EFL.basemap<-base_map(bbox = EFL.box,basemap = "positron",increase_zoom = 4,
                      API = APIkey)

reach.surv.dat<-aggregate(EFL.vast$survivaltable$ExpLife,by=list(Reach=EFL.vast$survivaltable$Reach),FUN=median)

surv.map<-ggplot()+EFL.basemap+
  geom_sf(data=EFL.background,col="#005BAC",alpha=.25)+
  geom_sf(data=EFL.vast$reachdata,col=1,lwd=2)+
  geom_sf(data=cbind(EFL.vast$reachdata,reach.surv.dat$x),aes(col=reach.surv.dat.x),linewidth=1.2)+
  coord_sf(xlim = EFL.box[c(1,3)],ylim = EFL.box[c(2,4)],expand=F)+
  theme_bw()+scale_color_viridis("Days",option = "plasma")+
  theme(legend.position = c(.01,.01),legend.justification = c(0,0))+
  annotation_scale(style="bar",bar_cols=1,height=unit(.15,"cm"),width_hint=.075,
                   pad_x = unit(2.5,"cm"))

png(filename= paste0(filepath,"East_Fork_Lewis/Supplemental_3.png"),width = 6,height = 4,units = "in",res = 300)
print(surv.map)
dev.off()

# Supplemental 2
orig.eval<-subset(EFL.vast$eval,Original)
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
qq.plot<-DharmaQQplot(EFL.vast)+
  geom_label(data=qq.label,aes(x=x,y=y,label=label),vjust=1,hjust=1)

dharm.label2<-data.frame(x=1,y=1,label="C")
dharm<-Dharmaplot(EFL.vast,.15,alpha = .25)+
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

png(filename= paste0(filepath,"East_Fork_Lewis/Supplemental_4.png"),width = 8,height = 8,units = "in",res = 300)
gridExtra::grid.arrange(grobs=list(res,qq.plot,dharm,cv.escape),ncol=2,nrow=2)
dev.off()


