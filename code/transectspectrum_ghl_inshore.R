
library(WaveletComp)

projectpath = "c:/"
setwd(projectpath)
datafilepath = paste0(projectpath,"/data/transects_ghl_ginr_inshore/")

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
  df_prof0$prof <- gsub(".csv","",paste(strsplit(files_prof[i],"_")[[1]][c(2)],collapse="-"))
  df_prof <- rbind(df_prof,df_prof0)
}
profiles <- unique(df_prof$prof)
df_prof <- df_prof[,-1] 
colnames(df_prof)[2] <- "Value"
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
df_meta_in <- read.csv(paste0(projectpath,"/data/df_meta_in.csv"))[,-1]
df_cwt_in <- merge(df_meta_in,df_agemodel)

write.csv(df_cwt_in,paste0(projectpath,"/data/df_cwt_in.csv"))



