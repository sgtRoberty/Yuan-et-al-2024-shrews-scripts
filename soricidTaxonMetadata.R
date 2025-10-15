rm(list = ls())
getwd()
# [D/F]:OneDrive - University of Cambridge\soricidPaper\R_code

### Load packages ###
library(ape)
library(phylotools)
library(reutils)
library(rentrez)
library(AnnotationBustR)
library(RCurl)
library(read.gb)

library(readr)
library(tidyr)
library(dplyr)
library(stringr)
library(purrr)
library(magrittr)

# Define file locations for morph and DNA
file_location_morph <- "../metadataForMorph/"
file_location_DNA <- "../metadataForDNA/"

# soricidCTMetadata
CTMetadata <- read.csv(file.path(file_location_morph, 
                                 "soricidCTMetadata.csv"))

soricidMetadata <- CTMetadata %>%
  # filter(!(Family %in% c("Macroscelididae", "Tenrecidae"))) %>% 
  # The code above removes Afrotherian taxa, no longer needed because of the "Exclude" column in soricidCTMetadata.csv
  filter(is.na(CTscan_Missing)) %>% # Remove taxa of missing CT scans
  mutate(FullName = if_else(nchar(trimws(Species)) > 0,
                            paste(trimws(Genus), trimws(Species), sep = " "),
                            trimws(Genus)),
         FullName = ifelse(Extinct == TRUE, paste0("†", FullName), FullName)) # Add a new column "FullName" and dagger "†" signs for extinct taxa

# soricidInstAbbrv.csv
table(soricidMetadata$Inst_Code)

write.csv(table(soricidMetadata$Inst_Code),
          row.names = FALSE,
          file = file.path(file_location_morph, 
                           "soricidInstAbbrv.csv"))

# soricidAllTaxaTaxonomy
soricidAllTaxaTaxonomy <- soricidMetadata %>%
  filter(nchar(trimws(Species)) > 0) %>%
  group_by(Family, Subfamily, FullName) %>%
  summarize() %>%
  ungroup()

table(soricidAllTaxaTaxonomy$Family)
table(soricidAllTaxaTaxonomy$Subfamily)

# soricidFamily.csv
write.csv(table(soricidAllTaxaTaxonomy$Family),
          row.names = FALSE,
          file = file.path(file_location_morph, 
                           "soricidFamily.csv"))

# soricidSubfamily.csv
write.csv(table(soricidAllTaxaTaxonomy$Subfamily),
          row.names = FALSE,
          file = file.path(file_location_morph, 
                           "soricidSubfamily.csv"))

# soricidTaxonomy.csv
write.csv(soricidAllTaxaTaxonomy,
          row.names = FALSE,
          file = file.path(file_location_morph, 
                           "soricidTaxonomy.csv"))

# Select living taxa (genus or species full names) for GenBank search
soricidLivingTaxa <- soricidMetadata %>%
  filter(is.na(Exclude)) %>% # Remove taxa of which "Exclude" = T
  filter(!Extinct) %>%
  pull(FullName) %>%
  unique()

# Total number of living species/taxa for GenBank search
length(soricidLivingTaxa)

# Write out all the living taxon names for GenBank Search
write.csv(soricidLivingTaxa,
          row.names = FALSE,
          file = file.path(file_location_DNA, 
                           "soricidLivingTaxa_GenBankSearch.csv"))

# Read in all the living taxon names for GenBank Search
soricidLivingTaxa <- read.csv(file.path(file_location_DNA, 
                                         "soricidLivingTaxa_GenBankSearch.csv"))[[1]]

# Generate search term "searchOrganismNames" for GenBank search
searchOrganismNames <- paste0(soricidLivingTaxa, "[organism]") %>%
  paste(collapse = " OR ") %>%
  trimws()

print(searchOrganismNames)


# Read in new taxon names
soricidNewTaxa <- read.csv(file.path(file_location_DNA, 
                                     "soricidLivingTaxa_GenBankSearch_newTaxa.csv"))[[1]]
