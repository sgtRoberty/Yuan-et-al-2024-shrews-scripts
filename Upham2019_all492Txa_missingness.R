rm(list = ls())

getwd()

library(dplyr)

file_location <- "../Thesis/tables/shrewPhylos/"

upham <- read.csv(file.path(file_location, "Upham2019_eulipotyphlaPatchClade_all492Taxa.csv"))
uphamMissingness <- read.csv(file.path(file_location, "Upham2019_eulipotyphlaPatchClade_all492Taxa_missingness.csv"))

uphamMissingness <- uphamMissingness[,3:6]

combinedDF <- merge(upham, uphamMissingness, by = "Name", all = TRUE)

write.csv(combinedDF, 
          file.path(file_location, "Upham2019_all492Taxa_missingness.csv"))
