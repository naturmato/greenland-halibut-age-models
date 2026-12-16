
library(dplyr)
library(ggplot2)
library(purrr)   # "map2_dbl"
library(rlang)   # "sym"



projectpath = "c:/"
setwd(projectpath)
datafilepath = paste0(projectpath,"/data/")
plotpath = paste0(projectpath,"/plots/")
date0 <- as.Date("01-01",format="%m-%d")  # Reference date for adjustments


# Transect CWT Model: 
# West Offshore
##############################################

# Transect CWT model
df_cwt_off <- read.csv(paste0(datafilepath,"df_cwt_off.csv"))[,-1]
colnames(df_cwt_off)[which(colnames(df_cwt_off) %in% "Length")] <- "length"

# Number of days from Jan 1st
df_cwt_off$date <- as.Date(df_cwt_off$TimeStart,format="%Y-%m-%d")
doy <- as.numeric(format(df_cwt_off$date, "%j"))
doy0 <- as.numeric(format(date0, "%j"))
diff_days <- doy - doy0

# Adjust ages
cols <- c("age_A","age_B1","age_B2","age_C1","age_C2","age_C3",
          "age_D1","age_D2","age_D3","age_D4","age_D5")
for (col in cols) {
  new <- paste0(col, "a")
  new_r <- paste0(col, "ar")
  new_p <- paste0(col,"p")
  df_cwt_off[[new_p]]  <- df_cwt_off[[col]] + 1  # Add one year to all values (core not counted)
  df_cwt_off[[new]]  <- df_cwt_off[[col]] - diff_days/365 + 1  # Age at Jan 1st; Must add one year to all values (core not counted)
  df_cwt_off[[new_r]] <- round(df_cwt_off[[new]]) # Round to nearest integer, i.e. "age bins" for stat comparisons
}



# Transect CWT Model: 
# Nuuk Fjord + Ameralik
##############################

df_cwt_in <- read.csv(paste0(datafilepath,"df_cwt_in.csv"))[,-1]
colnames(df_cwt_in)[1:20] <- tolower(colnames(df_cwt_in)[1:20])

# Number of days from Jan 1st
df_cwt_in$date <- as.Date(df_cwt_in$date,format="%Y-%m-%d")
doy <- as.numeric(format(df_cwt_in$date, "%j"))
doy0 <- as.numeric(format(date0, "%j"))
diff_days <- doy - doy0

# Adjust ages
cols <- c("age_A","age_B1","age_B2","age_C1","age_C2","age_C3",
          "age_D1","age_D2","age_D3","age_D4","age_D5")
for (col in cols) {
  new_p <- paste0(col, "p")
  new <- paste0(col, "a")
  new_r <- paste0(col, "ar")
  df_cwt_in[[new_p]]  <- df_cwt_in[[col]] + 1  # Add one year to all values (core not counted)
  df_cwt_in[[new]]  <- df_cwt_in[[col]] - diff_days/365 + 1 # Adjusted age to Jan 1st
  df_cwt_in[[new_r]] <- round(df_cwt_in[[new]]) # Rounded adjusted age
}


# Multimodal Cohort Model
#########################

df_mm <- read.csv(paste0(datafilepath,"df_mm_jan01.csv"))[,-1]
df_mm$length <- df_mm$length_orig

# Pick N = 7 gaussians as the optimal model
df_mm <- df_mm[which(df_mm$Ngauss == 7),-1]


# Age readings for West Offshore 2022
#####################################

df_read_off <- read.csv(paste0(datafilepath,"df_offshore_readings.csv"))[,-1]
colnames(df_read_off) <- tolower(colnames(df_read_off))
df_read_off$date <- as.Date(df_read_off$timestart,format="%Y-%m-%d")

# Adjust the age labels to January 1st
doy <- as.numeric(format(df_read_off$date, "%j"))
doy0 <- as.numeric(format(date0, "%j"))
diff_days <- doy - doy0
df_read_off$age_adj <- df_read_off$age + diff_days/365  # Adjust up to survey date

# Add standard deviation to length measurements per whole age
df_agg <- aggregate(df_read_off$length,by=list(df_read_off$age),function(x) sd(x,na.rm=T))
colnames(df_agg) <- c("age","length_sd")
df_read_off <- merge(df_read_off,df_agg,all=TRUE)


# Age Labels for Nuuk Fjord + Ameralik, 2025
############################################


df_read_in <- read.csv(paste0(datafilepath,"df_inshore_readings.csv"))
colnames(df_read_in) <- tolower(colnames(df_read_in))

# Adjust the age labels to January 1st
df_read_in$date <- as.Date(df_read_in$timestart,format="%Y-%m-%d")
doy <- as.numeric(format(df_read_in$date, "%j"))
doy0 <- as.numeric(format(date0, "%j"))
diff_days <- doy - doy0
df_read_in$age_adj <- df_read_in$age + diff_days/365  # Adjust up to survey date

# Add standard deviation to length measurements per whole age
df_agg <- aggregate(df_read_in$length,by=list(df_read_in$age),function(x) sd(x,na.rm=T))
colnames(df_agg) <- c("age","length_sd")
df_read_in <- merge(df_read_in,df_agg,all=TRUE)


#
# Statistical Comparison
#
# Select one case at a time & run the next two blocks manually
#
##############################################################


# Case: Inshore comparison
#       CWT vs Multimodal
df_set1 <- df_cwt_in
df_set2 <- df_mm
x=as.numeric(df_set2$age)
y=df_set2$length_adj
savedfile = "inshore_CWTvsMultimodal"

#       CWT vs Readings
df_set1 <- df_cwt_in
df_set2 <- df_read_in
x=as.numeric(df_set2$age_adj) 
y=df_set2$length
savedfile = "inshore_CWTvsReadings"


# Case: Offshore comparison
#       CWT vs Readings
df_set1 <- df_cwt_off
df_set2 <- df_read_off
# In case of capping the lengths:
#df_set1 <- df_set1[-which(df_set1$length > 70),]
#df_set2 <- df_set2[-which(df_set2$length > 70),]
x=as.numeric(df_set2$age_adj)
y=df_set2$length
savedfile = "offshore_CWTvsReadings"




# Calculate the z-score, percentage offset and RMSE
###################################################

str_age <- c("age_Aar","age_B1ar","age_B2ar","age_C1ar","age_C2ar","age_C3ar","age_D1ar","age_D2ar","age_D3ar",
             "age_D4ar","age_D5ar")  # For the transect CWT model
fac_age <- as.factor(str_age)

df_z <- data.frame()
df_score <- data.frame()

for(s in 1:length(str_age)){
  
  col <- sym(str_age[s])
  
  mod_stats <- df_set1 %>%
    group_by(age=!!col) %>%
    summarize(
      mean_mod = mean(length),
      median_mod = median(length),
      sd_mod = sd(length),
      n_mod = n(),
      .groups="drop"
    )
  colnames(mod_stats)[1] <- "age"
  compare <- left_join(mod_stats, df_set2, by = "age")
  
  compare <- compare %>%
   mutate(
     z_mean = (mean_mod - length) / sqrt(sd_mod^2+length_sd^2),
    z_median = (median_mod - length) / sqrt(sd_mod^2+length_sd^2)
  )
  
  rmse <- sqrt(mean((compare$mean_mod - compare$length)^2,na.rm=T))
  ind <- which(is.na(compare$z_mean) %in% TRUE)
  if(length(ind) > 0){
  compare <- compare[-which(is.na(compare$z_mean) %in% TRUE),]
  }
  compare$rmse <- rmse
  compare$age_set <- str_age[s]
  compare$percentile_ref <- map2_dbl(
    compare$age,
    #compare$mean_ref,
    compare$length,
    function(a, Lref){
      x <- df_set1$length[df_set1[[str_age[s]]] == a]
      if (length(x) == 0 || all(is.na(x))) return(NA_real_)
      F <- ecdf(x)
      F(Lref)
    }
  )
  df_z <- rbind(df_z,as.data.frame(compare))
  df_score <- rbind(df_score,data.frame(age_set=str_age[s],z_score=abs(mean(compare$z_mean)),perc_score=abs(mean(compare$percentile_ref-0.5)),rmse_score=compare$rmse[1],
                                        score=abs(mean(compare$z_mean))+abs(mean(compare$percentile_ref-0.5))+0.1*compare$rmse[1]))
  
}



# Calculate statistical agreement in
# von Bertalanfy Growth function parameters
###########################################


# Age columns used in set 1:
str_age <- c("age_Ap","age_B1p","age_B2p","age_C1p","age_C2p","age_C3p","age_D1p","age_D2p","age_D3p",
             "age_D4p","age_D5p")
x_fit <- c(0:16)

fitpar_set2 <- nls(y~yinf*(1-exp(-k*(x-t0))),start=list(yinf=90,k=0.2,t0=0))
y_fit_set2 <- summary(fitpar_set2)[[10]][1]*(1-exp(-summary(fitpar_set2)[[10]][2]*(x_fit-summary(fitpar_set2)[[10]][3])))
# summary(fitpar_set2)[[10]] shows you the best fit parameters

df_bert <- data.frame()
for(i in 1:length(str_age)){
  
  ind_col <- which(colnames(df_set1) %in% str_age[i])
  df_set1a <- df_set1
  
  x1=as.numeric(df_set1a[,ind_col])
  y1=df_set1a$length

  fitpar <- nls(y1~yinf*(1-exp(-k*(x1-t0))),start=list(yinf=79.7,k=0.121,t0=-0.03))
  y_fit_mod <- summary(fitpar)[[10]][1]*(1-exp(-summary(fitpar)[[10]][2]*(x_fit-summary(fitpar)[[10]][3])))
  
  z_linf <- abs(summary(fitpar)[[10]][1]-summary(fitpar_set2)[[10]][1])/sqrt(summary(fitpar)[[10]][4]^2+summary(fitpar_set2)[[10]][4]^2)
  z_k <- abs(summary(fitpar)[[10]][2]-summary(fitpar_set2)[[10]][2])/sqrt(summary(fitpar)[[10]][5]^2+summary(fitpar_set2)[[10]][5]^2)
  z_t0 <- abs(summary(fitpar)[[10]][3]-summary(fitpar_set2)[[10]][3])/sqrt(summary(fitpar)[[10]][6]^2+summary(fitpar_set2)[[10]][6]^2)
  
  df_bert <- rbind(df_bert,data.frame(method=str_age[i],z_linf=z_linf,z_k=z_k,z_t0=z_t0,
                                      linf=summary(fitpar)[[10]][1],linf_sd=summary(fitpar)[[10]][4],
                                      k=summary(fitpar)[[10]][2],k_sd=summary(fitpar)[[10]][5],
                                      t0=summary(fitpar)[[10]][3],t0_sd=summary(fitpar)[[10]][6]))
  
}



write.csv(df_score,paste0(datafilepath,"df_score_",savedfile,".csv"))
write.csv(df_bert,paste0(datafilepath,"df_bert_",savedfile,".csv"))


# Stop for each case here

# # # # # # # # # # # # #



#
##
## PLOTS
##
###########
##############


# Prepare the data sets for plotting (CWT & readings -> boxplot and Multimodal -> scatter)
all_ages <- as.character(0:17)


# Offshore
##########

all_ages <- as.character(1:17)

df_plot1 <- df_cwt_off
df_plot3 <- df_read_off

modelpick <- c("A","B2")  # pick these manually
modelpickcol <- c("age_Aar","age_B2ar")  # and these too

p_off <- list()

for(i in 1:length(modelpick)){
  
  #model <- paste0("CWT: ",modelpick[i])
  model <- "CWT"
  
  df_plot1$age_f <- factor(df_plot1[[modelpickcol[i]]], levels = all_ages)
  df_plot3$age_f <- factor(df_plot3$age,levels=all_ages)
  
  df_plot1$set <- model
  df_plot3$set <- "Readings"
  df_plot1a <- df_plot1[,match(c("age_f","length","set"),colnames(df_plot1))]
  df_plot3a <- df_plot3[,match(c("age_f","length","set"),colnames(df_plot3))]
  df_plot <- rbind(df_plot1a, df_plot3a)
  
  
  p_off <- append(p_off, 
                 ggplot(data=df_plot, aes(x = as.factor(age_f), y=length,fill=set)) +
                   geom_boxplot(
                     position = position_dodge(width = 0.6),
                     width = 0.5,
                     alpha = 0.7,
                     size = 0.8
                   ) +
                   #scale_x_discrete(drop = FALSE, breaks = c(as.character(1:10), "12", "14", "16")) +
                   scale_x_discrete(breaks = c(as.character(2*c(1:5)), "12","14","16"), drop = FALSE) +  
                   scale_y_continuous(breaks = 10 * 0:11, limits = c(0, 110)) +
                   xlab(bquote("Age")) +
                   #ylab("Length (cm)") +
                   ylab(if(i == 1) "Length (cm)" else NULL) +
                   theme(
                     text        = element_text(size = 24),
                     plot.title  = element_text(hjust = 0.5,face="bold",size=24),
                     axis.text.x = element_text(size=24, angle=0, face="bold"),
                     #axis.text.y = element_text(size=24, angle=0, face="bold"),
                     axis.text.y = if(i == 1)
                       element_text(size = 24, angle = 0, face = "bold")
                     else
                       element_blank(),
                     axis.ticks.x = element_line(size=1.8),
                     #axis.ticks.y = element_line(size=1.8),
                     axis.ticks.y = if(i == 1)
                       element_line(size = 1.8)
                     else
                       element_blank(),
                     panel.background = element_rect(fill = "white", colour = NA),
                     plot.background  = element_rect(fill = "white", colour = NA),
                     panel.grid.major = element_line(color="grey70", linetype="dashed", linewidth=0.3),
                     #panel.grid.minor = element_line(color="grey85", linetype="dashed", linewidth=0.2),
                     panel.grid.minor = element_blank(),
                     legend.text = if(i == 2) element_text(size=22) else element_blank(),
                     legend.title = element_blank(),
                     legend.position = if(i == 2) c(0.7, 0.2) else "none",
                     legend.spacing.y = if(i == 2) unit(0.05, "cm") else unit(0,"cm"),
                     legend.key.height = if(i == 2) unit(0.5, "cm") else unit(0,"cm"),
                     legend.background = element_rect(
                       fill = "white"
                     ),
                     legend.direction = "vertical",
                   ) +
                   scale_fill_manual(
                     values = setNames(
                       c("white","red"),
                       c(model,"Readings")
                     )
                   ) +
                   ggtitle(modelpick[i])  
  )
  
  ggsave(
    paste0("CWTvsMultimodalvsReadings_offshore_",modelpick[i],"_jan01.tif"),
    width = 6.0,
    height = 6.,
    dpi = 300
  )     
  
}

# Plot all three together in one plot
library(patchwork)
(p_off[[1]] | p_off[[2]] ) +
  plot_layout(widths = c(1,1))
ggsave(paste0("CWTvsMultimodalvsReadings_offshore_jan01_",modelpick[1],"_",modelpick[2],".tif"),width=10.8,height=6,dpi=300)




# Inshore
##########

all_ages <- as.character(1:17)

df_plot1 <- df_cwt_in
df_plot2 <- df_mm
df_plot3 <- df_read_in

df_plot2$length_up <- df_plot2$length_orig+df_plot2$length_sd
df_plot2$length_low <- df_plot2$length_orig-df_plot2$length_sd

modelpick <- c("D3","D5")
modelpickcol <- c("age_D3ar","age_D5ar")

p_in <- list()

for(i in 1:length(modelpick)){
  
  #model <- paste0("CWT: ",modelpick[i])
  model <- "CWT"
  
  df_plot1$age_f <- factor(df_plot1[[modelpickcol[i]]], levels = all_ages)
  df_plot2$age_f <- factor(df_plot2$age, levels = all_ages)
  df_plot3$age_f <- factor(df_plot3$age,levels=all_ages)
  
  df_plot1$set <- model
  df_plot2$set <- "Multimodal"
  df_plot3$set <- "Readings"
  df_plot1a <- df_plot1[,match(c("age_f","length","set"),colnames(df_plot1))]
  df_plot3a <- df_plot3[,match(c("age_f","length","set"),colnames(df_plot3))]
  df_plot <- rbind(df_plot1a, df_plot3a)
  
  
  p_in <- append(p_in, 
    ggplot(data=df_plot, aes(x = as.factor(age_f), y=length,fill=set)) +
    geom_boxplot(
      position = position_dodge(width = 0.6),
      width = 0.5,
      alpha = 0.7,
      size = 0.8
    ) +
    scale_x_discrete(breaks = c(as.character(2*c(1:5)), "12","14"), drop = FALSE) +  
    #scale_x_discrete(drop = FALSE) +
    scale_y_continuous(breaks = 10 * 0:11, limits = c(0, 90)) +
    geom_point(data=df_plot2, aes(x=age_f, y=length, color=set), size=3) +
    geom_line(data=df_plot2,aes(x=age,y=length_up,color=set),linetype="longdash",size=0.8)+
    geom_line(data=df_plot2,aes(x=age,y=length_low,color=set),linetype="longdash",size=0.8)+
    xlab(bquote("Age")) +
    #ylab("Length (cm)") +
    ylab(if(i == 1) "Length (cm)" else NULL) +
    theme(
      text        = element_text(size = 24),
      plot.title  = element_text(hjust = 0.5,face="bold",size=24),
      axis.text.x = element_text(size=24, angle=0, face="bold"),
      #axis.text.y = element_text(size=24, angle=0, face="bold"),
      axis.text.y = if(i == 1)
        element_text(size = 24, angle = 0, face = "bold")
      else
        element_blank(),
      axis.ticks.x = element_line(size=1.8),
      #axis.ticks.y = element_line(size=1.8),
      axis.ticks.y = if(i == 1)
        element_line(size = 1.8)
      else
        element_blank(),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.grid.major = element_line(color="grey70", linetype="dashed", linewidth=0.3),
      #panel.grid.minor = element_line(color="grey85", linetype="dashed", linewidth=0.2),
      panel.grid.minor = element_blank(),
      legend.text = if(i == 2) element_text(size=22) else element_blank(),
      legend.title = element_blank(),
      legend.position = if(i == 2) c(0.7, 0.2) else "none",
      legend.spacing.y = if(i == 2) unit(0.05, "cm") else unit(0,"cm"),
      legend.key.height = if(i == 2) unit(0.5, "cm") else unit(0,"cm"),
      legend.background = element_rect(
        fill = "white"
      ),
      legend.direction = "vertical",
    ) +
    scale_fill_manual(
      values = setNames(
        c("white","red"),
        c(model,"Readings")
      )
    ) +
    scale_color_manual(
      values = c(
        "Multimodal" = "blue"
      )
    )+
    ggtitle(modelpick[i])  
  )
  
  ggsave(
    paste0("CWTvsMultimodalvsReadings_inshore_",modelpick[i],"_jan01.tif"),
    width = 6.0,
    height = 6.,
    dpi = 300
  )     

}

# Plot all three together in one plot
library(patchwork)
(p_in[[1]] | p_in[[2]] ) +
  plot_layout(widths = c(1,1))
#ggsave(paste0("CWTvsMultimodalvsReadings_inshore_jan01.tif"),width=10.8,height=6,dpi=300)
ggsave(paste0("CWTvsMultimodalvsReadings_inshore_jan01_",modelpick[1],"_",modelpick[2],".tif"),width=10.8,height=6,dpi=300)


# Check variance model vs labels
################################

# Retrieve a sample from readings matching the number in the transect CWT model output
df_read_offs <- df_read_off[sample(nrow(df_read_off), size = dim(df_cwt_off)[1], replace = FALSE), ]
df_read_offa <- aggregate(df_read_offs$length,by=list(df_read_offs$age),function(x) sd(x))
colnames(df_read_offa) <- c("age","length_sd")
df_read_offa$set <- "Readings"

df_cwt_offa <- aggregate(df_cwt_off$length,by=list(df_cwt_off$age_B1ar),sd)
colnames(df_cwt_offa) <- c("age","length_sd")
df_cwt_offa$set <- "B1"
df_plot <- rbind(df_cwt_offa,df_read_offa)
df_cwt_offa <- aggregate(df_cwt_off$length,by=list(df_cwt_off$age_D4ar),sd)
colnames(df_cwt_offa) <- c("age","length_sd")
df_cwt_offa$set <- "D4"
df_plot <- rbind(df_cwt_offa,df_plot)
df_cwt_offa <- aggregate(df_cwt_off$length,by=list(df_cwt_off$age_D5ar),sd)
colnames(df_cwt_offa) <- c("age","length_sd")
df_cwt_offa$set <- "D5"
df_plot <- rbind(df_cwt_offa,df_plot)

#df_plot <- rbind(df_mod_data1a,df_read_offa)

ggplot(data=df_plot,mapping=aes(x=age,y=length_sd,color=set))+
  geom_line(size=1.5)+
  xlab(bquote("Age"))+
  ylab(expression(sigma[Length] ~ "(cm)"))+
  #ggtitle(paste0("Age - Length : Checking for Method C2 & C3"))+
  theme(text = element_text(size=24),
        axis.text.x = element_text(size=24,angle=0,face="bold"),
        axis.text.y = element_text(size=24,angle=0,vjust=0.5,face="bold"),
        axis.title.y = element_text(vjust=0.3),
        axis.ticks.x = element_line(size=1.6),
        axis.ticks.y = element_line(size=1.6),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.grid.major = element_line(color="grey70", linetype="dashed", linewidth=0.3),
        panel.grid.minor = element_line(color="grey85", linetype="dashed", linewidth=0.2),
        legend.text = element_text(size=22), 
        legend.title = element_text(size=22) ) +  
  scale_color_manual(
    values = c(
      "B1" = "blue",
      "D4" = "purple",
      "D5" = "orange",
      "Readings" = "red"
    )
  )+
  scale_x_continuous(breaks=c(2*c(0:5),c(12,14,16)),limits=c(0,16))+
  scale_y_continuous(breaks=(4*c(0:5)),limits=c(0,22))

ggsave(
  "LengthSDs_B1D4D5vsReadings_02.tif",
  width = 7.7,
  height = 6.0,
  dpi = 300
)    

