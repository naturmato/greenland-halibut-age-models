
library(pracma)
library(ggplot2)

projectpath = "c:/"
setwd(projectpath)
plotpath = paste0(projectpath,"/plots/")
datafilepath = paste0(projectpath,"/data/")
setwd("c:/projects/otolith_v2/paper2026/data/multimodal_analysis/")

# Create plots?
# trig_plot = 1 = Yes
trig_plot = 0


# Read length-frequency data file
#################################

# Read ready file
df_ghl <- read.csv(paste0(datafilepath,"df_ghl_lengthfreq_nuup.csv"))[,-1]

# Which column is used in the fit?
pickcol <- "count"

arr_year <- c(2017:2025)
n_years <- length(arr_year)

# 'Count' = Count / Sum(Count)|year - this was also used as input values in MultimodalBestFit_ghl.py
x <- df_ghl$length[which(df_ghl$length <= 65 & is.na(df_ghl$countpor) %in% FALSE & is.na(match(df_ghl$year,arr_year)) == FALSE)]
y <- df_ghl[which(df_ghl$length <= 65 & is.na(df_ghl$countpor) %in% FALSE & is.na(match(df_ghl$year,arr_year)) == FALSE),match(pickcol,colnames(df_ghl))]
list_x <- lapply(1:n_years,function(x) df_ghl$length[which(df_ghl$length <= 65 & is.na(df_ghl$count) %in% FALSE & df_ghl$year == arr_year[x])])

# Calculate total count per year (used in comparison to the model probability density output)
totcount <- aggregate(df_ghl$count,by=list(df_ghl$year),sum)
colnames(totcount) <- c("year","count")


# Retrieve Gaussian best-fit parameters
# Perform statistics
#######################################

# Initiate parameters
arr_ngauss <- c(4:11)  # Number of
arr_set <- as.character(c(1:length(arr_ngauss)))

# Adjusted values in reference to Jan 1st each year
# arr_date = first day of survey for each year
                                                                               #2024
arr_date <- as.Date(c("10-08","09-14","05-14","05-06","05-11","05-09","04-16","09-18","09-04"),format="%m-%d")
date0 <- as.Date("04-01",format="%m-%d")
doy <- as.numeric(format(arr_date, "%j"))
doy0 <- as.numeric(format(date0, "%j"))
diff_days <- doy - doy0         # Difference in days from date0
diff_days[diff_days < 0] <- diff_days[diff_days < 0] + 365 # Adjust negative values
frac_year <- 1+diff_days / 365  # Fraction of a year since date0

# Initiate arrays
arr_rmse <- rep(NA,length(arr_ngauss))
arr_aic <- rep(NA,length(arr_ngauss))
arr_vbgf <- rep(NA,length(arr_ngauss))
df_coh <- data.frame()


for(k in 1:length(arr_ngauss)){

  # Read the Gaussian parameter matrix files
  mu <- as.matrix(read.csv(paste0("mu-",as.character(arr_ngauss[k]),".csv"), header = FALSE))
  sigma <- as.matrix(read.csv(paste0("sigma-",as.character(arr_ngauss[k]),".csv"), header = FALSE))
  amp <- as.matrix(read.csv(paste0("amp-",as.character(arr_ngauss[k]),".csv"), header = FALSE))
  
  # Sort the matrices by the increment of mu (if needed)
  ord <- apply(mu, 2, order)
  mu_sorted <- sapply(seq_len(ncol(mu)), function(j) mu[ord[, j], j])
  sigma_sorted <- sapply(seq_len(ncol(sigma)), function(j) sigma[ord[, j], j])
  amp_sorted <- sapply(seq_len(ncol(amp)), function(j) amp[ord[, j], j])
  
  # Adjust mu with respect to Jan 1st
  mu_adj <- rbind(0,mu_sorted)
  for(j in 2:dim(mu_adj)[1]){
    mu_adj[j,] <- mu_adj[j-1,] + (mu_adj[j,]-mu_adj[j-1,])/frac_year
  }
  mu_adj <- mu_adj[-1,]
  
  # Calculate mean values of mu
  mu_mean0 <- sapply(1:arr_ngauss[k],function(x) weighted.mean(mu_sorted[x,],amp_sorted[x,],na.rm=T))
  mu_mean1 <- sapply(1:arr_ngauss[k],function(x) weighted.mean(mu_adj[x,],amp_sorted[x,],na.rm=T))
  mu_mean2 <- sapply(1:arr_ngauss[k],function(x) mean(mu_adj[x,],na.rm=T))
  mu_sd <- sapply(1:arr_ngauss[k],function(x) sd(mu_sorted[x,],na.rm=T))
  
  arr_age <- c(1:dim(mu)[1])
  
  # Save calculated mu-values into dataframe
  df_coh <- rbind(df_coh,data.frame(Ngauss=rep(arr_ngauss[k],length(arr_age)),age=arr_age,length_orig=mu_mean0,length_adj=mu_mean1,length_sd=mu_sd))

  # Calculate best-fit values
  df_fit <- data.frame()
  for(t in 1:length(arr_year)){
    yfit <- Reduce(`+`, lapply(1:arr_ngauss[k], function(x) {
      amp_sorted[x, t] * dnorm(list_x[[t]], mean = mu_sorted[x, t], sd = sigma_sorted[x, t])
    }))
    yfitadj <- yfit*totcount$count[which(totcount$year == arr_year[t])]
    df_fit <- rbind(df_fit,data.frame(year=rep(arr_year[t],length(yfit)),length=list_x[[t]],yfit=yfitadj))
  }
  df_fit$group <- "Model"
  
  # RMSE:
  arr_rmse[k] <- rmserr(y,df_fit$yfit)$rmse
  RSS <- sum((y - df_fit$yfit)^2)

  # AIC:
  n_AIC=length(y)
  #k_AIC=9*(3*(arr_ngauss[k]-2)-1)+3  # k = n_years * (3 * (n_modes-2) - 1)  # This is for counting every parameter as a degree of freedom
  k_AIC=9*arr_ngauss[k]  # Treating each gaussian as a collected parameter (due to restrictions)
  arr_aic[k] <- 2*k_AIC + n_AIC * log(RSS/n_AIC) 

  # Average all mu, sigma, A
  mu_av <- unlist(lapply(1:dim(mu_sorted)[1],function(x) mean(mu_sorted[x,])))
  sigma_av <- unlist(lapply(1:dim(sigma_sorted)[1],function(x) mean(sigma_sorted[x,])))
  amp_av <- unlist(lapply(1:dim(amp_sorted)[1],function(x) mean(amp_sorted[x,],na.rm=T)))
  
  # von Bertalanffy Stability:
  x=c(1:length(mu_av))
  fitpar <- nls(mu_av ~ Linf*(1-exp(-kpar*(x-t0))),start=list(Linf=70,kpar=0.2,t0=0.3)) 
  Linf <- summary(fitpar)[[10]][1]
  kpar <- summary(fitpar)[[10]][2]
  t0 <- summary(fitpar)[[10]][3]
  mu_exp <- Linf*(1-exp(-kpar*(c(1:arr_ngauss[k])-t0)))
  arr_vbgf[k] <- (1/((arr_ngauss[k]-1)))*sum((mu_av-mu_exp)^2)
  
  
  # Various plots
  ###############
  
  if(trig_plot == 1){
    
  # # # Plot model vs length-frequency data for all years
    # df_plot <- data.frame(x=c(1:length(y)),y=y,y_fit=y_fit)
    # ggplot(df_plot,aes(x=x,y=y))+
    #   geom_line(size=1.5)+#for example
    #   geom_line(data=df_plot,aes(x=x,y=y_fit),color="Red",size=1.5)+
    #   labs(x="index (length)",y="norm count")+
    #   ggtitle("")+
    #   theme(text = element_text(size=20),
    #         axis.text.x = element_text(size=22,angle=90,face="bold"),
    #         axis.text.y = element_text(size=22,angle=90,vjust=0.5,face="bold"),
    #         axis.title.y = element_text(vjust=0.3),
    #         axis.ticks.x = element_line(size=1.6),
    #         axis.ticks.y = element_line(size=1.6))
    # ggsave(
    #   paste0("cohort_fit_",as.character(arr_ngauss[k]),"_peaks.png"),
    #   width = 7.25,
    #   height = 6.25,
    #   dpi = 1000
    # )


    # Create facet plot for length-frequency data + model
    #####################################################

    df_data <- df_ghl[,c(1,2,match(pickcol,colnames(df_ghl)))]
    df_data$group <- "Data"
    colnames(df_fit)[3] <- colnames(df_data)[3]
    df_plot <- rbind(df_data,df_fit)
    colnames(df_plot)[3] <- "count"
  
    p1 = ggplot(df_plot, aes(x = length, y = count,color=group,group=group)) +
      geom_point(size=1.5) +
      geom_line() +
      facet_grid(year ~ ., switch = "y", scales = "free_y") +
      labs(x = "Length (cm)", y = "", color = "Set") +
      #ggtitle("Length Frequency")+
      theme(text = element_text(size=18),
            axis.text.x = element_text(size=16,angle=0,face="bold"),
            axis.text.y = element_blank(),
            axis.ticks.x = element_line(size=1.6),
            axis.ticks.y = element_blank(),
            panel.grid = element_blank(),
            plot.margin = margin(4, 4, 4, 4),
            panel.background = element_rect(fill = "white", colour = NA),
            plot.background  = element_rect(fill = "white", colour = NA),
            strip.background = element_blank(),
            strip.placement = "outside",
            strip.text.y.left = element_text(size = 18, angle=30, face = "bold"),
            panel.grid.major = element_line(
              colour = "grey85",
              linetype = "dashed",
              linewidth = 0.2
            ),
            legend.text = element_text(size=18),  
            legend.title = element_text(size=18),
            plot.title = element_text(hjust = 1,size=28,face="bold")
      )+
      scale_color_manual(
        values = c(
          "Data" = "blue",
          "Model" = "red"
        )
      )+
      scale_x_continuous(limits = c(10,70),breaks=10*c(1:7))+
      ggtitle("A")
      #scale_y_continuous(limits = c(0,1),breaks=c(0,1))
  
    ggsave(
      paste0("cohort_fit_facet_",as.character(arr_ngauss[k]),"_peaks.tif"),
      width = 6.7,
      height = 6,
      dpi = 300
  
    )
  

    # Plot the fitted parameters amp, mu, sigma:
    #############################################
  
    df_mu <- expand.grid(
      age  = arr_age,
      year = arr_year
    )
    df_mu$amp <- as.vector(amp_sorted)
    
    p_amp <- ggplot(data = df_mu, aes(x = age, y = year, fill = amp)) +
      geom_raster() +
      labs(x = "Age", y = "Year", fill = "A") +
      theme_minimal(base_size = 14) +
      theme(
        text        = element_text(size = 24),
        plot.title  = element_text(hjust = 0.5),
        axis.text.x = element_text(size=24, angle=0, face="bold"),
        axis.text.y = element_text(size=24, angle=0, face="bold"),
        axis.ticks.x = element_line(size=1.8),
        axis.ticks.y = element_line(size=1.8),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.grid.major = element_line(color="grey70", linetype="dashed", linewidth=0.3),
        panel.grid.minor = element_line(color="white", linetype="dashed", linewidth=0.2),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.text = element_text(size = 22),
        legend.title = element_text(size = 22),
        legend.margin = margin(0,0,0,0),
        legend.box.margin = margin(0,0,0,0)
      ) +
      labs(fill=NULL)+
      ggtitle(expression(A))+
      guides(
        fill = guide_colourbar(
          direction = "horizontal",
          title.position = "top",
          barwidth = unit(6, "cm"),
          barheight = unit(0.4, "cm")
        )
      ) +
      scale_fill_gradient(
        low  = "black",
        high = "yellow"
      )+
      scale_y_continuous(breaks = 2016+c(1:9),trans="reverse") +
      scale_x_continuous(breaks = c(1:7))
    ggsave(paste0("amp-",as.character(arr_ngauss[k]),".tif"),width=4.5,height=6,dpi=300)
    
    
    
    df_mu <- expand.grid(
      age  = arr_age,
      year = arr_year
    )
    df_mu$mu <- as.vector(mu_sorted)
    
    p_mu <- ggplot(data = df_mu, aes(x = age, y = year, fill = mu)) +
      geom_raster() +
      labs(
        x = "Age",
        y = NULL,           # removes y-axis label
        fill = expression(sigma)
      ) +
      theme_minimal(base_size = 14) +
      theme(
        text = element_text(size = 24),
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(size = 24, angle = 0, face = "bold"),
        axis.text.y  = element_blank(),
        axis.ticks.x = element_line(linewidth = 1.8),
        axis.ticks.y = element_blank(),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background = element_rect(fill = "white", colour = NA),
        panel.grid.major = element_line(
          color = "grey70",
          linetype = "dashed",
          linewidth = 0.3
        ),
        panel.grid.minor = element_line(
          color = "white",
          linetype = "dashed",
          linewidth = 0.2
        ),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.text = element_text(size = 22),
        legend.title = element_text(size = 22),
        legend.margin = margin(0,0,0,0),
        legend.box.margin = margin(0,0,0,0)
      ) +
      labs(fill=NULL)+
      ggtitle(expression(mu))+
      guides(
        fill = guide_colourbar(
          direction = "horizontal",
          title.position = "top",
          barwidth = unit(6, "cm"),
          barheight = unit(0.4, "cm")
        )
      ) +
      scale_fill_gradient(
        low = "black",
        high = "yellow"
      ) +
      scale_y_continuous(
        breaks = 2016 + (1:9),
        trans = "reverse"
      ) +
      scale_x_continuous(breaks = 1:7)
    ggsave(paste0("mu-",as.character(arr_ngauss[k]),".tif"),width=3.6,height=6,dpi=300)
  

  
    df_sigma <- expand.grid(
      age  = arr_age,
      year = arr_year
    )
    df_sigma$sigma <- as.vector(sigma_sorted)
    
    p_sigma <- ggplot(data = df_sigma, aes(x = age, y = year, fill = sigma)) +
      geom_raster() +
      labs(
        x = "Age",
        y = NULL,           # removes y-axis label
        fill = expression(sigma)
      ) +
      theme_minimal(base_size = 14) +
      theme(
        text = element_text(size = 24),
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(size = 24, angle = 0, face = "bold"),
        axis.text.y  = element_blank(),
        axis.ticks.x = element_line(linewidth = 1.8),
        axis.ticks.y = element_blank(),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background = element_rect(fill = "white", colour = NA),
        panel.grid.major = element_line(
          color = "grey70",
          linetype = "dashed",
          linewidth = 0.3
        ),
        panel.grid.minor = element_line(
          color = "white",
          linetype = "dashed",
          linewidth = 0.2
        ),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.text = element_text(size = 22),
        legend.title = element_text(size = 22),
        legend.margin = margin(0,0,0,0),
        legend.box.margin = margin(0,0,0,0)
      ) +
      labs(fill=NULL)+
      ggtitle(expression(sigma))+
      guides(
        fill = guide_colourbar(
          direction = "horizontal",
          title.position = "top",
          barwidth = unit(6, "cm"),
          barheight = unit(0.4, "cm")
        )
      ) +
      scale_fill_gradient(
        low = "black",
        high = "yellow"
      ) +
      scale_y_continuous(
        breaks = 2016 + (1:9),
        trans = "reverse"
      ) +
      scale_x_continuous(breaks = 1:7)
    ggsave(paste0("sigma-",as.character(arr_ngauss[k]),".tif"),width=3.6,height=6,dpi=300)


    # # # Plot averaged Gaussians (skip)
    # # #########################

    # Average all mu, sigma, A
    mu_av <- unlist(lapply(1:dim(mu_sorted)[1],function(x) mean(mu_sorted[x,])))
    sigma_av <- unlist(lapply(1:dim(sigma_sorted)[1],function(x) mean(sigma_sorted[x,])))
    amp_av <- unlist(lapply(1:dim(amp_sorted)[1],function(x) mean(amp_sorted[x,],na.rm=T)))

    x0 <- 0.1*c(1:650)
    df_agegaussav <- data.frame()
    for(kk in 1:(dim(mu_sorted)[1])){
      yfit <- amp_av[kk] * dnorm(x0, mean = mu_av[kk], sd = sigma_av[kk])
      df_agegaussav <- rbind(df_agegaussav,data.frame(age=kk,length=x0,yfit=yfit))
    }
    df_agegaussav$age <- as.factor(df_agegaussav$age)

    p2 = ggplot(data=df_agegaussav,mapping=aes(x=length,y=yfit,color=age))+
      geom_line(linewidth = 1.4, size=1.5)+
      xlab("Length (cm)")+
      ylab("Density")+
      ggtitle("Average Age Distribution")+
      theme(text = element_text(size=20),
            axis.text.x = element_text(size=20,angle=0,face="bold"),
            axis.text.y = element_text(size=20,angle=90,vjust=0.5,face="bold"),
            axis.title.y = element_text(vjust=0.3),
            axis.ticks.x = element_line(size=1.6),
            axis.ticks.y = element_line(size=1.6),
            panel.grid = element_blank(),
            plot.margin = margin(4, 4, 4, 4),
            panel.background = element_rect(fill = "white", colour = NA),
            plot.background  = element_rect(fill = "white", colour = NA),
            panel.grid.major = element_line(
              color = "grey70",
              linetype = "dashed",
              linewidth = 0.3
            ),
            panel.grid.minor = element_line(
              colour = "grey85",
              linetype = "dashed",
              linewidth = 0.2
            ),
            legend.text = element_text(size=20),  # Adjust size as needed
            legend.title = element_text(size=20)  # Adjust size as needed
      )+
      scale_x_continuous(breaks=10*c(0:6),limits=c(0,65))#+
    #scale_y_continuous(breaks=0.2*c(0:5),limits=c(0,0.1))

    ggsave(
      paste0("GaussiansAverage_",as.character(arr_ngauss[k]),"_gaussians.tif"),
      plot=p2,
      width = 6.7,
      height = 6.0,
      dpi = 1000
    )
    

    
    # # Calculate total count for each age group (skipped)
    # ##########################################
  
    df_fitd <- data.frame()
    for(t in 1:length(arr_year)){  # per year
      for(j in 1:dim(amp_sorted)[1]){  # per age
        yfit <- amp_sorted[j, t] * dnorm(list_x[[t]], mean = mu_sorted[j, t], sd = sigma_sorted[j, t])
        yfitadj <- yfit*totcount$count[which(totcount$year == arr_year[t])]
        df_fitd <- rbind(df_fitd,data.frame(year=rep(arr_year[t],length(yfit)),length=list_x[[t]],yfit=yfitadj,j=j))
      }
    }
    agg <- aggregate(df_fitd$yfit,by=list(df_fitd$j,df_fitd$length),mean)
    colnames(agg) <- c("mode","length","count")
    agg$mode <- as.character(agg$mode)
    #ggplot(data=agg,aes(x=length,y=count,color=mode))+geom_line()

    p2 = ggplot(data=agg,mapping=aes(x=length,y=count,color=mode))+
      geom_line(linewidth = 1.4, size=1.5)+
      geom_point(size=2)+
      xlab("Length (cm)")+
      ylab("Count")+
      #ggtitle("Average Age Distribution")+
      theme(text = element_text(size=18),
            axis.text.x = element_text(size=18,angle=0,face="bold"),
            axis.text.y = element_text(size=18,angle=90,vjust=0.5,face="bold"),
            axis.title.y = element_text(vjust=0.3),
            axis.ticks.x = element_line(size=1.6),
            axis.ticks.y = element_line(size=1.6),
            panel.grid = element_blank(),
            plot.margin = margin(4, 4, 4, 4),
            panel.background = element_rect(fill = "white", colour = NA),
            plot.background  = element_rect(fill = "white", colour = NA),
            panel.grid.major = element_line(
              color = "grey70",
              linetype = "dashed",
              linewidth = 0.3
            ),
            panel.grid.minor = element_line(
              colour = "grey85",
              linetype = "dashed",
              linewidth = 0.2
            ),
            legend.text = element_text(size=18),  
            legend.title = element_text(size=18),
            plot.title = element_text(hjust = 1,size=28,face="bold")
      )+
      scale_x_continuous(breaks=10*c(0:6),limits=c(0,65))+
    ggtitle("B") 
    #scale_y_continuous(breaks=0.2*c(0:5),limits=c(0,0.1))

    ggsave(
      paste0("AverageCountPerAgePerYear_",as.character(arr_ngauss[k]),"_gaussians.png"),
      plot=p2,
      width = 6.7,
      height = 6.0,
      dpi = 1000
    )


    
    
    # Combined plots for manuscript figures
    if(k==4){
      
      library(patchwork)
      (p_amp | p_mu | p_sigma) +
        plot_layout(widths = c(1.07,1,1))
      ggsave(paste0("pdf-",as.character(arr_ngauss[k]),".tif"),width=10.8,height=6,dpi=300)
      
      (p1 | p2 ) +
        plot_layout(widths = c(1.15,1))
      ggsave(paste0("Figure_3.tif"),width=10.8,height=6,dpi=300)
      
    }
  
  }  # trig_plot
  
  
}

write.csv(df_coh,paste0(datafilepath,"df_mm_jan01.csv"))


# Calculate the statistical score
#################################

# Could add rmse, although it is indirectly part of aic. It enhances n = 7 as the most optimal solution
#rmse_penalty <- (arr_rmse-min(arr_rmse))/(max(arr_rmse)-min(arr_rmse))
aic_penalty <- (arr_aic-min(arr_aic))/(max(arr_aic)-min(arr_aic))
vbgf_penalty <- (arr_vbgf-min(arr_vbgf))/(max(arr_vbgf)-min(arr_vbgf))
penalty <- 0.5*aic_penalty + 0.5*vbgf_penalty
df_penalty <- data.frame(ngauss=arr_ngauss,penalty=penalty)

p = ggplot(data=df_penalty,mapping=aes(x=ngauss,y=penalty))+
  geom_point(size=7)+
  geom_line(size=1)+
  xlab("N")+
  ylab("Penalty")+
  theme(text = element_text(size=24),
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(size=24,angle=0,face="bold"),
        axis.text.y = element_text(size=24,angle=0,vjust=0.5,face="bold"),
        axis.title.y = element_text(vjust=0.3),
        axis.ticks.x = element_line(size=1.8),
        axis.ticks.y = element_line(size=1.8),
        panel.grid = element_blank(),
        plot.margin = margin(4, 4, 4, 4),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.grid.major = element_line(
          color = "grey70",
          linetype = "dashed",
          linewidth = 0.3
        ),
        panel.grid.minor = element_line(
          colour = "grey85",
          linetype = "dashed",
          linewidth = 0.2
        )
  )+
  #theme_bw(base_size = 10) +
  scale_x_continuous(breaks=arr_ngauss,limits=c(min(arr_ngauss),max(arr_ngauss)))#+
#scale_y_continuous(breaks=0.05*c(0:7),limits=c(0,0.3)) 

ggsave(
  "penalty.tif",
  plot=p,
  width = 6.7,
  height = 6.0,
  dpi = 300
)   





