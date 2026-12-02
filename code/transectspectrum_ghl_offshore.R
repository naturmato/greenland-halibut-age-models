
library(WaveletComp)

projectpath = "c:/"
setwd(projectpath)
datafilepath = paste0(projectpath,"/data/transects_ghl_ginr_offshore/")

# Frequency limits to wavelet transform (periods in pixels)
#lowper = round((84/111)*15)  # Used for images that are scaled differently than GINR
#upper = round((84/111)*250)  
lowper = 15
upper = 250


# Retrieve transects
####################

files <- list.files(path = datafilepath, pattern = NULL, all.files = FALSE,
                    full.names = FALSE, recursive = TRUE,
                    ignore.case = FALSE, include.dirs = FALSE)
files_prof <- files[grep("prof",files)]
df_prof <- data.frame()
for(i in 1:length(files_prof)){
  df_prof0 <- read.csv2(paste0(datafilepath,gsub(" ","",files_prof[i])),sep=",") 
  df_prof0$prof <- paste(strsplit(files_prof[i],"-")[[1]][c(1:2)],collapse="-")  
  df_prof <- rbind(df_prof,df_prof0)
}
profiles <- unique(df_prof$prof)
df_prof$Value <- as.numeric(df_prof$Value)
profsample <- unique(df_prof$prof)


# Apply the transect spectrum model
###################################

df_agemodel <- data.frame()
for(jj in 1:length(profsample)){
  
  # Prepare the transect profile data
  df_pick <- df_prof[which(df_prof$prof %in% profsample[jj]),]
  cslength <- dim(df_pick)[1]
  colnames(df_pick) <- c("x","cs","image")
  df_pick$csn <- 2*(df_pick$cs-min(df_pick$cs))/(max(df_pick$cs)-min(df_pick$cs))-1
  
  # Apply the continuous wavelet transform
  wave <- analyze.wavelet(df_pick,"csn",loess.span=0,dj=0.02,n.sim=1,upperPeriod=upper,lowerPeriod=lowper)
  
  
  # Find indices along i
  ######################
  
  # Where max wave power is:
  maxes <- unlist(lapply(1:dim(wave$Power)[2],function(i) which(wave$Power[,i] == max(wave$Power[,i],na.rm=T))[1]))
  
  # Where the average ridge is:
  ridge_mean <- unlist(lapply(1:dim(wave$Ridge)[2],function(i) round(mean(which(wave$Ridge[,i] == 1)))))  # just the mean
  ridge_mean_powers <- round(unlist(lapply(1:dim(wave$Power)[2],function(i) weighted.mean(which(wave$Ridge[,i] == 1),wave$Power[which(wave$Ridge[,i] == 1),i]))))
  
  # Where the ridge of max wave power is:
  ridges <- rep(NA,cslength)
  mat_ridge <- as.matrix(wave$Ridge)
  mat_wave0 <- wave$Power
  mat_wave0[which(mat_ridge == 0)] <- 0
  for(i in 1:dim(mat_wave0)[2]){
    swave <- sum(mat_wave0[,i])
    if(swave > 0){
      ridges[i] <- which(mat_wave0[,i] == max(mat_wave0[,i]))
    }
  }
  
  
  # Method A:
  ###########
  
  age_A = mean(unlist(lapply(1:dim(wave$Power)[2],function(i)
    sum(wave$Power[,i]*(cslength/wave$Period),na.rm=T)/sum(wave$Power[,i],na.rm=T))))
  
  
  # Method B:
  ###########
  
  # Global mean value of age with weighted on averaged spectral power value for all pixels
  age_B1 = cslength/(sum(wave$Power.avg*wave$Period)/sum(wave$Power.avg))
  
  # Locate the maximum of the global mean wave power value for all pixels
  age_B2 = cslength/wave$Period[which(wave$Power.avg == max(wave$Power.avg))]
  
  
  # Method C:
  # Maxes
  #######
  
  # Mean period value from all maxes
  age_C1 = cslength/mean(wave$Period[maxes])
  
  powers <- unlist(lapply(1:dim(wave$Power)[2],function(x) wave$Power[maxes[x],x]))
  age_C2 = cslength/weighted.mean(wave$Period[maxes],powers)  # weighted on wave power
  
  # Added step-by-step along the transect
  age_C3 = sum(1/(wave$Period[maxes]),na.rm=T)
  
  
  # Method D:
  # Ridges
  ###########
  
  # Mean period value from all maxes
  age_D1 = cslength/mean(wave$Period[ridges],na.rm=T)
  
  powers <- unlist(lapply(1:dim(wave$Power)[2],function(x) wave$Power[ridges[x],x]))
  age_D2 = cslength/weighted.mean(wave$Period[ridges],powers,na.rm=T)  # weighted on wave power
  
  # Added step-by-step along the transect, where ridge of max wave power is
  ind_missing <- which(is.na(ridges) %in% "TRUE") # Where no ridge has been defined
  age_D3a = sum(1/(wave$Period[ridges]),na.rm=T)
  age_D3 = age_D3a*(1+length(ind_missing)/cslength)  # includes proportional compensation for missing ridges
  
  # Added step-by-step along the transect, using mean value of all ridges for each pixel
  ind_missing <- which(is.na(ridge_mean) %in% "TRUE") # Where no ridge has been defined
  age_D4a = sum(1/(wave$Period[ridge_mean]),na.rm=T)
  age_D4 = age_D4a*(1+length(ind_missing)/cslength)  # includes proportional compensation for missing ridges
  
  # Again, weighted on wave power
  ind_missing <- which(is.na(ridge_mean_powers) %in% "TRUE") # Where no ridge has been defined
  age_D5a = sum(1/(wave$Period[ridge_mean_powers]),na.rm=T)
  age_D5 = age_D5a*(1+length(ind_missing)/cslength)  # includes proportional compensation for missing ridges
  
  
  df_agemodel <- rbind(df_agemodel,
                       data.frame(image=profsample[jj],
                                  intlength=cslength,
                                  age_A=age_A,
                                  age_B1=age_B1,age_B2=age_B2,
                                  age_C1=age_C1,age_C2=age_C2,age_C3=age_C3,
                                  age_D1=age_D1,age_D2=age_D2,age_D3=age_D3,age_D4=age_D4,age_D5=age_D5))
  
  
} # profile                                       

df_agemodel$image <- unlist(lapply(1:dim(df_agemodel)[1],function(x) paste(strsplit(df_agemodel$image[x],"-")[[1]][1],strsplit(df_agemodel$image[x],"-")[[1]][2],sep="-")))

# Merge with meta data
df_meta_off <- read.csv(paste0(projectpath,"/data/df_meta_off.csv"))[,-1]  # Removed PosW < 50 and PosN > 68.63 / PosW > 53.2 to generate this file
df_cwt_off <- merge(df_meta_off,df_agemodel)

write.csv(df_cwt_off,paste0(projectpath,"/data/df_cwt_off.csv"))


# # #

# Create plots of the transect and the CWT
# Only for single cases - first a sample must be chosen (=jj) and then lines 39-45 to be run

library(ggplot2)
library(RColorBrewer)


# CWT power

df_plot <- expand.grid(
  pixel = wave$axis.1,
  period = wave$Period
)

df_plot$power <- log10(as.vector(t(wave$Power)))
df_plot$ridge <- as.vector(t(wave$Ridge))
df_ridge <- subset(df_plot, ridge == 1)

ggplot(df_plot, aes(pixel, period, z = power)) +
  geom_contour_filled(breaks = c(-7,-2,-1.5,-1.25,-1.,-0.8,-0.6,-0.4,-0.2,0)) +
  geom_point(
    data = df_ridge,
    colour = "black",
    size = 1.5
  ) +
  scale_y_log10(breaks = c(15,30,60,120,240),expand = c(0, 0)) +
  scale_fill_brewer(
    palette = "RdYlBu",
    direction = -1
  )+
  labs(
    x = "Pixels from the core, x",
    y = "Period (pixels), T",
    title = "CWT Power, Log(P)"
    #fill = "Log(Power)"
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text = element_text(size = 20, ),
    axis.title = element_text(size = 20, ),
    axis.line = element_line(linewidth = 1.2),
    axis.ticks = element_line(linewidth = 1.2),
    axis.ticks.length = unit(0.3, "cm"),
    legend.text = element_text(size = 20),
    legend.title = element_text(size = 20, face = "bold"),
    plot.title = element_text(
      size = 24,
      hjust = 0.5   
    ),
    legend.position = "none"
  )+
  scale_x_continuous(
    expand = c(0, 0)
  )

ggsave(
  paste0(projectpath,"/plots/LengthSDs_B1D4D5vsReadings_02.png"),
  width = 6.0,
  height = 6.0,
  dpi = 1000
)  


# Transect profile

ggplot(data=df_pick,mapping=aes(x=x,y=cs))+
  geom_line(size=1.5)+
  xlab("Pixels from the core, x")+
  ylab("Brightness, b(x)")+
  ggtitle("Transect profile, TA-2055")+
  theme(text = element_text(size=20),
        axis.text.x = element_text(size=20,angle=0,face="bold"),
        axis.text.y = element_text(size=20,angle=0,vjust=0.5,face="bold"),
        axis.title.y = element_text(vjust=0.3),
        axis.ticks.x = element_line(size=1.6),
        axis.ticks.y = element_line(size=1.6),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.grid.major = element_line(color="grey70", linetype="dashed", linewidth=0.3),
        panel.grid.minor = element_line(color="grey85", linetype="dashed", linewidth=0.2),
        legend.text = element_text(size=22), 
        legend.title = element_text(size=22) ) 

ggsave(
  paste0(projectpath,"/plots/TransectProfile_TA2055.png"),
  width = 6.0,
  height = 6.0,
  dpi = 1000
)  