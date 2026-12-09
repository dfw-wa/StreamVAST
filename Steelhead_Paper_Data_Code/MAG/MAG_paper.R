source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_shapeprep.R")
library(sf)
library(sfnetworks)
library(ggplot2)

filepath<-"C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/"

startyear<-2005
endyear<-2024

redds<-read.csv(paste0(filepath,"All_tws_steelhead_redds.csv"))
redds$day<-as.integer(strftime(x = strptime(x=redds$survey_date,format="%m/%d/%Y"),format="%j"))
redds$Year<-as.integer(strftime(x = strptime(x=redds$survey_date,format="%m/%d/%Y"),format="%Y"))

# prune out all but winter run
redds<-subset(redds,day<=181)
redds<-subset(redds,Year>=startyear & Year<=endyear)

redds<-subset(redds,is.na(redd_longitude)==F)
redds<-subset(redds,management_basin=="Mill, Abernathy, Germany, Coal")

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
surveys<-subset(surveys,management_basin=="Mill, Abernathy, Germany, Coal")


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

##############################################################################################
# Let's do one of the combined MAG watersheds

MAG.frame<-frames2[frames2$R5_Frames_Name=="GAMCoal",]
MAG.frame<-st_cast(MAG.frame,"LINESTRING")

MAG.root<-st_transform(st_as_sf(data.frame(x=-123.1768,y=46.1866),coords = 1:2,crs="wgs84"),st_crs(R5hydro))
MAG.basin<-ExtractBasin(shape = R5hydro,root = MAG.root,extract.inner = T,attach.data = F,root.tolerance = 0,
                        basins = c("Mill Creek","Abernathy Creek", "Germany Creek"),
                        upper = c(-123.122072,46.185768),upper.crs = "wgs84",
                        exclude = c("Coal Creek","Coal Creek Slough"))

MAG.surveys<-MakeSurveyTracks(shape = MAG.basin,surveys = surveys,maxdist = 200,surveys.crs = "wgs84",
                              survey.coords = c("upper_lon","upper_lat","lower_lon","lower_lat"))
MAG.surveys2<-MAG.surveys[MAG.surveys$St_redds!="Tally Only",]

MAG.basin2<-PruneNetwork(network = MAG.basin,root = MAG.root,
                         match = rbind(st_as_sf(st_geometry(MAG.frame)),st_as_sf(st_geometry(MAG.surveys2))))
MAG.basin3<-AttachData(MAG.basin2,refshape = R5hydro,fields = "STRM_NAME")
MAG.basin4<-SimplifyNetwork(network = MAG.basin3,root=MAG.root,tolerance = 1500,preserve = "Columbia River")
MAG.basin5<-AttachData(MAG.basin4,refshape = R5hydro,fields = "STRM_NAME")
MAG.basin6<-SimplifyNetwork(network = MAG.basin5,tolerance = 1500,root=MAG.root,preserve = "Columbia River")
MAG.basin7<-AttachData(MAG.basin6,refshape = R5hydro,fields = "STRM_NAME")
MAG.basin8<-SimplifyNetwork(network = MAG.basin7,tolerance = 1500,root=MAG.root,preserve = "Germany Creek")
MAG.basin9<-AttachData(MAG.basin8,refshape = R5hydro,fields = "STRM_NAME")


hab<-rep(T,nrow(st_as_sf(activate(MAG.basin7,"edges"))))
bad.hab<-which(st_as_sf(activate(MAG.basin7,"edges"))$STRM_NAME=="Columbia River")
hab[bad.hab]<-F

MAG.reaches<-AssignReaches(network = MAG.basin7,targetsize = 6560,habitat = hab)
MAG.reaches2<-CheckNetwork(network = MAG.reaches,root = MAG.root)
MAG.edges<-st_as_sf(activate(MAG.reaches2,"edges"))

plot(MAG.edges[,"habitat"])

MAG.effort<-AssignEffort(shape = MAG.reaches2,surveys = MAG.surveys,key="header_id")
MAG.counts<-AssignCounts(shape=MAG.reaches2,surveys=MAG.surveys,effort=MAG.effort,
                         survey.counts="St_TR",geodata=redds.observed,
                         geodata.counts="redd_count",geodata.crs="wgs84",
                         geodata.coords=c("redd_longitude","redd_latitude"),
                         tolerance=250,key="header_id")

MAG.data<-FormatCounts(countdata = MAG.counts,effort = MAG.effort,
                       shape = MAG.reaches2,merge = T,key = "header_id")
names(MAG.data)[names(MAG.data)=="Count"]<-"Redds"

st_write(obj=st_transform(st_as_sf(activate(MAG.basin,"edges")),"wgs84"),
         dsn=paste0(filepath,"MAG/MAG_background.shp"),append = F)

###################################################################################
###################################################################################
# Let's do MAG combined models
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Functions_VASTutility.R")

library(tinyVAST)
library(ggplot2)
library(viridis)

MAG.vast<-ConstructStreamVAST(countdata = MAG.data,
                              reachdata = st_transform(MAG.edges,"wgs84"),
                              surveydata = st_transform(MAG.surveys,"wgs84"),
                              countname = "Redds")

MAG.vast<-SetTemporalFrame(streamvast=MAG.vast,Time = "Year",
                           startdate = paste0(startyear,"-01-01"),
                           enddate = paste0(endyear,"-06-30"),
                           season=c(1,1,6,30),padyear = T,padhabitat=T)

MAG.vast$vastmodel<- tinyVAST( data = MAG.vast$vastdata,
                               formula = Redds ~ 1 + s(Statday) + s(Year,bs="ps",m=1) + offset(log(Effort)),
                               spatial_domain = MAG.vast$vastnetwork,
                               space_columns = c("Lon","Lat"),
                               variable_column = "Species",
                               time_column = "Year",
                               distribution_column = "Dist",
                               space_term ="",
                               spacetime_term = "Redds -> Redds, 1, rho",
                               family=poisson(),
                               control = tinyVASTcontrol(getJointPrecision = TRUE))
MAG.vast$vastmodel$sdrep

# Generate Predictions
MAG.vast<-VASTpreds(streamvast = MAG.vast,makeauc = T,nsims = 500)
MAG.vast$stats

plotPredictionMap(streamvast = MAG.vast,background = MAG.frame,mapvar = "pred_Density_SE2",
                  legendname="Mean Redd Density")

########################################################################################
########################################################################################
source("C:/Users/harj3477/Jeremy Documents/R materials/StreamVAST/R/Survival_Functions.R")
library(INLA)

SOS.escape<-data.frame(Year=2005:2024,
                       Escapement=c(274,398,376,528,396,398,272,184,402,310,666,436,224,184,196,232,148,234,NA,NA))


survival.surveys<-MAG.vast$surveydata[MAG.vast$surveydata$Year!=2020 &
                                        MAG.vast$surveydata$St_redds!="Tally Only",]
MAG.vast2<-MAG.vast
MAG.vast2$surveydata<-st_transform(survival.surveys,"wgs84")

MAG.box<-st_bbox(MAG.vast$reachdata,crs="wgs84")
MAG.redds<-subset(redds,redd_longitude>=MAG.box[1] & redd_longitude<=MAG.box[3] &
                    redd_latitude>=MAG.box[2] & redd_latitude<=MAG.box[4])

MAG.redd.data<-MakeReddSurvival(streamvast = MAG.vast2,redds = MAG.redds,redd.ids = "redd_name_txt",
                                redd.coords = c("redd_longitude","redd_latitude"),
                                redd.crs = "wgs84",redd.status = "redd_status",survey.tol = 250)
MAG.mat<-AdjacencyMatrix(MAG.vast$reachdata)
MAG.redd.data<-subset(MAG.redd.data,complete)

# This is how we handle missing data for 2006 and 2020
missing.years<-MAG.vast$timetable$Year[MAG.vast$timetable$Year%in%MAG.redd.data$Year==F]
missing.dat<-MAG.redd.data[1:length(missing.years),]
missing.dat[,]<-NA
missing.dat$Year<-missing.years
MAG.redd.data<-rbind(missing.dat,MAG.redd.data)

MAG.inla.surv<-inla.surv(time=MAG.redd.data$min.duration/30,
                         event=rep(3,nrow(MAG.redd.data)),
                         time2 = MAG.redd.data$max.duration/30)

MAG.inla<-inla(MAG.inla.surv~f(Year,model="rw1")+f(Reach,model="besag",graph = MAG.mat),
               data=MAG.redd.data,family="gamma.surv",control.compute = list(waic=T,config=T))

MAG.vast<-SurvivalTable(model = MAG.inla,nsims=500,streamvast = MAG.vast,mult=30)
MAG.vast<-MakeEscapement(streamvast = MAG.vast,mult=1.62)
plotEscapement(MAG.vast,obs.escape = SOS.escape,ribbons = 50)

saveRDS(MAG.vast,paste0(filepath,"MAG/MAG_vastmodel_paper.rds"))
#MAG.vast<-readRDS(paste0(filepath,"MAG/MAG_vastmodel_paper.rds"))

################################################################################
################################################################################
# Cross Validation

cv.out<-StreamVASTCV(streamvast = MAG.vast,redd.data = MAG.redd.data,exclude.years = 2006)
saveRDS(cv.out,file = paste0(filepath,"MAG/cvdata.rds"))

################################################################################
# Figure 4 Density and Residuals

# The figures in the paper utilize the "positron" map background for several figures.
# Downloading the maps requires an API key, and non-commercial users can get one
# for free from Carto (https://carto.com/basemaps/apikey/). Because the background 
# is primarily cosmetic, the lines related to it have been
# commented out so the code will run smoothly for those without an API key.

APIkey<-"cb1_3x6l_1_8b6454b53a7965643f1cae0d"

library(basemapR)
library(gridExtra)
library(ggspatial)

# The basemapR package has not been updated in some time and I made a few extra modifications
source("C:/Users/harj3477/Jeremy Documents/R materials/Steelhead Paper Scripts/Data_Code_Archive/Basemap_modified.R")

MAG.background<-st_transform(st_as_sf(activate(MAG.basin,"edges")),"wgs84")
MAG.box2<-expand_bbox(bbox = MAG.box,X = -1000,Y=1000,X2 = -1000,Y2 = 1000)
MAG.basemap<-base_map(bbox = MAG.box2,
                      basemap = "positron",increase_zoom = 4,
                      API=APIkey)

orig.eval<-subset(MAG.vast$eval,Original)
dat.r<-cor(orig.eval$Density,orig.eval$fit_Density)
dat.RMSE<-sqrt(sum((orig.eval$Density-orig.eval$fit_Density)^2)/nrow(orig.eval))
dat.label<-data.frame(x=1,y=max(orig.eval$Density+1),
                      lab=paste0("r = ",round(dat.r,2),
                                 "\nRMSE = ",round(dat.RMSE,2)))

res1.label<-data.frame(x=max(orig.eval$fit_Density+1),y=max(orig.eval$Density+1),
                       label="B")
res1<-ggplot(data=orig.eval)+
  geom_point(aes(x=fit_Density+1,y=Density+1),alpha=.35)+
  geom_abline(slope = 1,intercept = 0,col=2,linetype=2,linewidth=1)+
  theme_bw()+xlab("Predicted Density+1")+ylab("Observed Density+1")+
  geom_label(data=dat.label,aes(x=x,y=y,label=lab),hjust=0,vjust=1)+
  scale_x_log10()+scale_y_log10()+
  geom_label(data=res1.label,aes(x=x,y=y,label=label),vjust=1)

dharm.label<-data.frame(x=1,y=1,label="C")
dharm1<-Dharmaplot(MAG.vast,.15,alpha = .3)+
  geom_label(data=dharm.label,aes(x=x,y=y,label=label),hjust=1,vjust=1)

datareach<-stats::aggregate(MAG.vast$preds$pred_Density,by=list(Reach=MAG.vast$preds$Reach),FUN=mean)
reachplot<-MAG.vast$reachdata
reachplot$preds<-datareach$x

dplot.label<-data.frame(x=MAG.box[3],y=MAG.box[4],label="A")

dplot<-ggplot()+MAG.basemap+
  geom_sf(data=MAG.background,col="#005BAC",alpha=.25)+
  geom_sf(data=reachplot,lwd=2)+
  geom_sf(data=reachplot,aes(col=preds),lwd=1.25)+theme_bw()+
  scale_color_viridis(option = "turbo",begin=.1,end = .9,name="Redds/km",na.value="grey75")+
  scale_x_continuous(limits = MAG.box[c(1,3)])+
  scale_y_continuous(limits = MAG.box[c(2,4)])+
  geom_label(data=dplot.label,aes(x=x,y=y,label=label),hjust=0,vjust=0)+
  theme_bw()+
  theme(axis.text.x = element_blank(),axis.title.x = element_blank())+
  theme(axis.text.y = element_blank(),axis.title.y = element_blank())+
  theme(legend.position = c(.01,.99),legend.justification = c(0,1))+
  annotation_scale(style="bar",bar_cols=1,height=unit(.15,"cm"),width_hint=.2)


png(filename= paste0(filepath,"Figure_4.png"),width = 11,height = 8,units = "in",res = 300)
grid.arrange(grobs=list(dplot,res1,dharm1),ncol=2,nrow=2,layout_matrix=matrix(nrow=2,ncol=2,data=c(1,1,2,3)),widths=c(4,3))
dev.off()

################################################################################
# Figure 5: Survival
#surv.hist<-plotSurvivalHistogram(table = MAG.vast$survivaltable,year = c(startyear:2005,2007:2019,2021:endyear))

MAG.box3<-basemapR::expand_bbox(bbox = MAG.box,X = -1000,
                                Y=1000,X2=-1200,Y2=1700)
MAG.basemap2<-base_map(bbox = MAG.box3,basemap = "positron",increase_zoom = 4,
                       API = APIkey)

reach.surv.dat<-aggregate(MAG.vast$survivaltable$ExpLife,by=list(Reach=MAG.vast$survivaltable$Reach),FUN=median)

surv.map<-ggplot()+MAG.basemap2+
  geom_sf(data=MAG.background,col="#005BAC",alpha=.25)+
  geom_sf(data=MAG.vast$reachdata,col=1,lwd=2)+
  geom_sf(data=cbind(MAG.vast$reachdata,reach.surv.dat$x),aes(col=reach.surv.dat.x),linewidth=1.2)+
  coord_sf(xlim = MAG.box3[c(1,3)],ylim = MAG.box3[c(2,4)],expand=F)+
  theme_bw()+scale_color_viridis("Days",option = "plasma")+
  theme(legend.position = c(.01,.99),legend.justification = c(0,1))+
  annotation_scale(style="bar",bar_cols=1,height=unit(.15,"cm"),width_hint=.2)

# Need to drop the two added lines out of MAG.redd.data
surv.line<-plotSurvivalCurves(streamvast = MAG.vast,data = MAG.redd.data[-(1:2),],
                              year = c(startyear:2005,2007:2019,2021:endyear),
                              mult=30)+xlim(NA,80)

png(filename= paste0(filepath,"Figure_5.png"),width = 10,height = 6,units = "in",res = 300)
grid.arrange(grobs=list(surv.map,surv.line),ncol=2,nrow=1)
dev.off()

################################################################################
# Figure 6: Spawner Abundance

# Identify the areas that are censused most regularly
effort.summary<-aggregate(list(Effort=MAG.vast$vastdata$Effort/MAG.vast$vastdata$Length),
                          by=list(Reach=MAG.vast$vastdata$Reach),FUN=sum)

census.reaches<-effort.summary$Reach[effort.summary$Effort>100]

plot(MAG.vast$reachdata$geometry)
plot(MAG.vast$reachdata$geometry[census.reaches],add=T,col=2)

Escape1<-plotEscapement(streamvast = MAG.vast,obs.escape = SOS.escape,title = "MAG Population: Escapement (Intensively Monitored Areas)",
                        ribbons=50,reaches = census.reaches,col=4)+ylab("Spawner Abundance")+xlab("Year")
Escape2<-plotEscapement(streamvast = MAG.vast,obs.escape = SOS.escape,title = "MAG Population: Escapement (All Areas)",
                        ribbons=50)+ylab("Spawner Abundance")+xlab("Year")

png(filename= paste0(filepath,"Figure_6.png"),width = 7,height = 7,units = "in",res = 300)
gridExtra::grid.arrange(grobs=list(Escape1,Escape2),nrow=2)
dev.off()

################################################################################
# Supplemental Figures

# 1 - doesn't need a survival map, MAG is in the main document

# 2 - diagnostics

res2.label<-data.frame(x=max(orig.eval$fit_Density+1),y=max(orig.eval$Density+1),
                       label="A")
res2<-ggplot(data=orig.eval)+
  geom_point(aes(x=fit_Density+1,y=Density+1),alpha=.25)+
  geom_abline(slope = 1,intercept = 0,col=2,linetype=2,linewidth=1)+
  theme_bw()+xlab("Predicted Density+1")+ylab("Observed Density+1")+
  geom_label(data=dat.label,aes(x=x,y=y,label=lab),hjust=0,vjust=1)+
  scale_x_log10()+scale_y_log10()+
  geom_label(data=res2.label,aes(x=x,y=y,label=label),vjust=1,hjust=1)

qq.label<-data.frame(x=1,y=1,label="B")
qq.plot<-DharmaQQplot(MAG.vast)+
  geom_label(data=qq.label,aes(x=x,y=y,label=label),vjust=1,hjust=1)

dharm.label2<-data.frame(x=1,y=1,label="C")
dharm2<-Dharmaplot(MAG.vast,.15,alpha = .25)+
  geom_label(data=dharm.label2,aes(x=x,y=y,label=label),hjust=1,vjust=1)



esc.cor<-cor(cv.out$EscapeCV$Escape,cv.out$EscapeCV$CVescape,use="complete.obs")
esc.label<-data.frame(x=min(cv.out$EscapeCV$Escape),y=max(cv.out$EscapeCV$Escape),
                      label=paste0("r = ",round(esc.cor,2)))
esc.label2<-data.frame(x=max(cv.out$EscapeCV$Escape),y=max(cv.out$EscapeCV$Escape),
                       label="D")

cv.escape<-ggplot(data=cv.out$EscapeCV)+
  geom_point(aes(x=CVescape,y=Escape),alpha=.25)+
  geom_abline(slope = 1,intercept = 0,col=2,linetype=2,linewidth=1)+
  theme_bw()+ylab("Spawner Abundance")+xlab("Spawner Abundance (Cross-validated)")+
  geom_label(data=esc.label,aes(x=x,y=y,label=label),hjust=0,vjust=1)+
  geom_label(data=esc.label2,aes(x=x,y=y,label=label),hjust=1,vjust=1)+
  scale_x_continuous(transform = "log10",breaks = c(.01,.1,1,10,100),labels = c(.01,.1,1,10,100))+
  scale_y_continuous(transform = "log10",breaks = c(.01,.1,1,10,100),labels = c(.01,.1,1,10,100))+
  theme_bw()+ylab("Spawner Abundance")+xlab("Spawner Abundance (Cross-validated)")

png(filename= paste0(filepath,"MAG/Supplemental_Fig_15.png"),width = 8,height = 8,units = "in",res = 300)
gridExtra::grid.arrange(grobs=list(res2,qq.plot,dharm2,cv.escape),ncol=2,nrow=2)
dev.off()
