

# This supplementary code checks which otolith (right or left) that
# the transects have been drawn on
###################################################################


filepath <- "/data/transects_ghl_ginr_offshore/"


files <- list.files(path = filepath, pattern = NULL, all.files = FALSE,
                    full.names = FALSE, recursive = TRUE,
                    ignore.case = FALSE, include.dirs = FALSE)
xfiles <- files[grep("xcoords",files)]


df_side <- data.frame()
arr_coord <- rep(NA,length(xfiles))
for(i in 1:length(xfiles)){
  df <- read.csv2(paste0(filepath,xfiles[i]),sep=",") 
  arr_coord[i] <- df$x.coordinate[1]
  if(arr_coord[i] < 1200){
    df_side <- rbind(df_side,data.frame(side="left",image=paste(strsplit(xfiles[i],"-")[[1]][1],strsplit(xfiles[i],"-")[[1]][2],sep="-")))
  } else {  
    df_side <- rbind(df_side,data.frame(side="right",image=paste(strsplit(xfiles[i],"-")[[1]][1],strsplit(xfiles[i],"-")[[1]][2],sep="-")))
  }
}



