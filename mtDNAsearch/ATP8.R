rm(list = ls())
getwd()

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

file_location <- "../GenBankSeqs/ATP8"

dir.create(file.path(file_location))
dir.create(file.path(file_location, "ATP8_ALL"))
dir.create(file.path(file_location, "ATP8_LONGSEQ"))
dir.create(file.path(file_location, "ATP8_LONGSEQ_FINAL"))

exclude_terms <- "(scaffold OR predicted OR unverified OR whole genome shotgun sequence)"

# Read in all the living taxon names for GenBank Search
# Generate search term "searchOrganismNames" for GenBank search
soricidLivingTaxa <- read.csv(file.path(file_location_DNA, 
                                        "soricidLivingTaxa_GenBankSearch.csv"))[[1]]

searchOrganismNames <- paste0(soricidLivingTaxa, "[organism]") %>%
  paste(collapse = " OR ") %>%
  trimws()

##### ATP8 #####
# NOTE: esearch() function gives an error message. entrez_search() used instead.
ATP8_esearch <- entrez_search(
  db = "nucleotide",
  term = paste0("(",
                paste0(subset(mtDNAterms, Locus == "ATP8")$Name, 
                       collapse = " OR "),
                ") AND (",
                trimws(searchOrganismNames),
                ") AND (mitochondrion OR mitochondrial) NOT ",
                exclude_terms),
  use_history = TRUE
)

ATP8_esearch

##### ALL sequences #####
# Accession number list
efetch(webenv = ATP8_esearch[["web_history"]]$WebEnv,
       querykey = ATP8_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "acc",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ATP8_ALL_AccNum.txt")
)
# GenBank format file
efetch(webenv = ATP8_esearch[["web_history"]]$WebEnv,
       querykey = ATP8_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ATP8_ALL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(webenv = ATP8_esearch[["web_history"]]$WebEnv,
       querykey = ATP8_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "ATP8_ALL_BatchEntrez_NOSEQ.gb")
)

# Read in the accession number list
ATP8_acc_list <- read.table(file.path(file_location, 
                                      "ATP8_ALL_AccNum.txt"))
ATP8_acc_list <- as.character(ATP8_acc_list[,1])

##### LONGest SEQuences #####
# Find the longest sequence for each species
ATP8_acc_list_longseq <- FindLongestSeq(ATP8_acc_list) 
# Longest sequence metadata
write.csv(ATP8_acc_list_longseq, 
          file = file.path(file_location, 
                           "ATP8_LONGSEQ_Metadata.csv")
)

ATP8_acc_list_longseq <- read.csv(file.path(file_location, 
                                            "ATP8_LONGSEQ_Metadata.csv"))
# Longest sequence accession number list
writeLines(ATP8_acc_list_longseq$Accession,
           file.path(file_location, 
                     "ATP8_LONGSEQ_AccNum.txt")
)
# GenBank format file
efetch(ATP8_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ATP8_LONGSEQ_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(ATP8_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "ATP8_LONGSEQ_BatchEntrez_NOSEQ.gb")
)

##### \biotools\extract_genes.pl used to extract ATP8 Read README_ALL.txt and README_LONGSEQ.txt for further notes. #####

##### ALL #####
ATP8_ALL <- 
  read.fasta(file.path(file_location, 
                       "ATP8_ALL/ATP8.fa"))

ATP8_ALL <- 
  add_taxon_info(file.path(file_location, 
                           "ATP8_ALL_BatchEntrez_NOSEQ.gb"),
                 ATP8_ALL)

ATP8_ALL$organism_AccNum <- paste(ATP8_ALL$organism,
                                  ATP8_ALL$seq.name, 
                                  sep = "_")

dat2fasta(ATP8_ALL %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "ATP8_ALL/ATP8_ALL_named.fasta")
)

write.csv(ATP8_ALL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(ATP8_ALL$seq.text)),
          file.path(file_location, 
                    "ATP8_ALL/ATP8_ALL_named_Metadata.csv")
)

##### LONGSEQ #####
ATP8_LONGSEQ <- 
  read.fasta(file.path(file_location, 
                       "ATP8_LONGSEQ/ATP8.fa"))

ATP8_LONGSEQ <- 
  add_taxon_info(file.path(file_location, 
                           "ATP8_LONGSEQ_BatchEntrez_NOSEQ.gb"),
                 ATP8_LONGSEQ)

ATP8_LONGSEQ$organism_AccNum <- paste(ATP8_LONGSEQ$organism,
                                      ATP8_LONGSEQ$seq.name, 
                                      sep = "_")

dat2fasta(ATP8_LONGSEQ %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "ATP8_LONGSEQ/ATP8_LONGSEQ_named.fasta")
)

write.csv(ATP8_LONGSEQ %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(ATP8_LONGSEQ$seq.text)),
          file.path(file_location, 
                    "ATP8_LONGSEQ/ATP8_LONGSEQ_named_Metadata.csv")
)

##### FASTA to NEXUS #####
write.nexus.data(read.FASTA(file.path(file_location, 
                                      "ATP8_ALL/ATP8_ALL_named_ALGN.fasta")), 
                 file.path(file_location, 
                           "ATP8_ALL/ATP8_ALL_named_ALGN.nex"),
                 interleaved = F)

##### Dendroscope #####
print(paste0(read.csv(file.path(file_location, 
                                "ATP8_LONGSEQ/ATP8_LONGSEQ_named_Metadata.csv"))$Accession, 
             collapse = "|"))

##### LONGSEQ FINAL #####
ATP8_acc_list_longseq_FINAL <- 
  read.csv(file.path(file_location, 
                     "ATP8_LONGSEQ/ATP8_LONGSEQ_named_Metadata_checked_FINAL.csv"))

# GenBank format file
efetch(ATP8_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ATP8_LONGSEQ_FINAL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(ATP8_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "ATP8_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb")
)

# Read in the FASTA file
ATP8_LONGSEQ_FINAL <- 
  read.fasta(file.path(file_location, 
                       "ATP8_LONGSEQ_FINAL/ATP8.fa"))

# Add taxonomic information
ATP8_LONGSEQ_FINAL <- 
  add_taxon_info(file.path(file_location, 
                           "ATP8_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb"),
                 ATP8_LONGSEQ_FINAL,
                 family = F,
                 subfamily = F,
                 subspecies = F)

# Substitute names
# Chimarrogale himalayica
# Merge two Erinaceus species
ATP8_LONGSEQ_FINAL$organism <- gsub("Chimarrogale_leander", 
                                    "Chimarrogale_himalayica", 
                                    ATP8_LONGSEQ_FINAL$organism)

ATP8_LONGSEQ_FINAL$organism <- gsub("Erinaceus_(concolor|europaeus)", 
                                    "Erinaceus_spp", 
                                    ATP8_LONGSEQ_FINAL$organism)

ATP8_LONGSEQ_FINAL$organism <- gsub("Scapanus_(latimanus|orarius|townsendii)", 
                                    "Scapanus_spp", 
                                    ATP8_LONGSEQ_FINAL$organism)

# Write a FASTA file
dat2fasta(ATP8_LONGSEQ_FINAL %>%
            select(organism, seq.text) %>%
            rename(seq.name = organism),
          file.path(file_location, 
                    "ATP8_LONGSEQ_FINAL/ATP8_LONGSEQ_FINAL_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
# The metadata should be the same as ATP8_LONGSEQ/ATP8_LONGSEQ_named_Metadata_checked_FINAL.csv

write.csv(ATP8_LONGSEQ_FINAL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(ATP8_LONGSEQ_FINAL$seq.text)),
          file.path(file_location, 
                    "ATP8_LONGSEQ_FINAL/ATP8_LONGSEQ_FINAL_named_Metadata.csv")
)
