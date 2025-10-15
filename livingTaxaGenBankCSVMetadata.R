rm(list = ls())

getwd()

library(dplyr)

file_location <- "../alignments/LONGSEQ_FINAL_named_Metadata_csv/"

csvFileList <- list.files(path = file_location,
                          pattern = ".csv",
                          recursive = F)
combinedDF <- NULL
for (csvFile in csvFileList) {
  df <- read.csv(file.path(file_location, csvFile))
  df <- df[, -1]
  df <- df[, -ncol(df)]
  colnames(df)[2] <- paste0("acc.", gsub("_LONGSEQ_FINAL_named_Metadata.csv", 
                                         "",
                                         csvFile))
  
  # If combinedDF is NULL (i.e., first iteration), set it to df
  if (is.null(combinedDF)) {
    combinedDF <- df
  } else {
    # Merge the current dataframe (df) with the existing combinedDF using the "Species" column
    combinedDF <- merge(combinedDF, df, by = "Species", all = TRUE)
  }
}

write.csv(combinedDF, 
          file.path(file_location, "livingTaxaGenBankAccNumList.csv"))
