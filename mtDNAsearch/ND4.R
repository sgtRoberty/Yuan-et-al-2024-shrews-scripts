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

file_location <- "../GenBankSeqs/ND4"

dir.create(file.path(file_location))
dir.create(file.path(file_location, "ND4_ALL"))
dir.create(file.path(file_location, "ND4_LONGSEQ"))
dir.create(file.path(file_location, "ND4_LONGSEQ_FINAL"))

exclude_terms <- "(scaffold OR predicted OR unverified OR whole genome shotgun sequence)"

# Read in all the living taxon names for GenBank Search
# Generate search term "searchOrganismNames" for GenBank search
soricidLivingTaxa <- read.csv(file.path(file_location_DNA, 
                                        "soricidLivingTaxa_GenBankSearch.csv"))[[1]]

searchOrganismNames <- paste0(soricidLivingTaxa, "[organism]") %>%
  paste(collapse = " OR ") %>%
  trimws()

##### ND4 #####
# NOTE: esearch() function gives an error message. entrez_search() used instead.
ND4_esearch <- entrez_search(
  db = "nucleotide",
  term = paste0("(",
                paste0(subset(mtDNAterms, Locus == "ND4")$Name, 
                       collapse = " OR "),
                ") AND (",
                trimws(searchOrganismNames),
                ") AND (mitochondrion OR mitochondrial) NOT ",
                exclude_terms),
  use_history = TRUE
)

ND4_esearch

##### ALL sequences #####
# Accession number list
efetch(webenv = ND4_esearch[["web_history"]]$WebEnv,
       querykey = ND4_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "acc",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ND4_ALL_AccNum.txt")
)
# GenBank format file
efetch(webenv = ND4_esearch[["web_history"]]$WebEnv,
       querykey = ND4_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ND4_ALL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(webenv = ND4_esearch[["web_history"]]$WebEnv,
       querykey = ND4_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "ND4_ALL_BatchEntrez_NOSEQ.gb")
)

# Read in the accession number list
ND4_acc_list <- read.table(file.path(file_location, 
                                      "ND4_ALL_AccNum.txt"))
ND4_acc_list <- as.character(ND4_acc_list[,1])

##### LONGest SEQuences for new taxa #####
newTaxa <- read.csv(file.path(file_location_DNA, 
                              "soricidLivingTaxa_GenBankSearch_newTaxa.csv"))[[1]]

newTaxaSearchOrganismNames <- paste0(newTaxa, "[organism]") %>%
  paste(collapse = " OR ") %>%
  trimws()

ND4_newTaxa_esearch <- entrez_search(
  db = "nucleotide",
  term = paste0("(",
                paste0(subset(mtDNAterms, Locus == "ND4")$Name, 
                       collapse = " OR "),
                ") AND (",
                trimws(newTaxaSearchOrganismNames),
                ") AND (mitochondrion OR mitochondrial) NOT ",
                exclude_terms),
  use_history = TRUE
)

ND4_newTaxa_esearch

efetch(webenv = ND4_newTaxa_esearch[["web_history"]]$WebEnv,
       querykey = ND4_newTaxa_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "acc",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ND4_newTaxa_AccNum.txt")
)

efetch(webenv = ND4_newTaxa_esearch[["web_history"]]$WebEnv,
       querykey = ND4_newTaxa_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ND4_newTaxa_BatchEntrez.gb")
)

ND4_newTaxa_acc_list <- read.table(file.path(file_location, 
                                             "ND4_newTaxa_AccNum.txt"))
ND4_newTaxa_acc_list <- as.character(ND4_newTaxa_acc_list[,1])

# Find the longest sequence for each species
ND4_newTaxa_acc_list_longseq <- FindLongestSeq(ND4_newTaxa_acc_list)
# Longest sequence metadata
write.csv(ND4_newTaxa_acc_list_longseq, 
          file = file.path(file_location, 
                           "ND4_LONGSEQ_Metadata.csv")
)

ND4_newTaxa_acc_list_longseq <- read.csv(file.path(file_location, 
                                                   "ND4_LONGSEQ_Metadata.csv"))
# Longest sequence accession number list
writeLines(ND4_newTaxa_acc_list_longseq$Accession,
           file.path(file_location, 
                     "ND4_LONGSEQ_AccNum.txt")
)
# GenBank format file
efetch(ND4_newTaxa_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ND4_LONGSEQ_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(ND4_newTaxa_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "ND4_LONGSEQ_BatchEntrez_NOSEQ.gb")
)

##### \biotools\extract_genes.pl used to extract ND4 Read README_ALL.txt and README_LONGSEQ.txt for further notes. #####

##### ALL #####
ND4_ALL <- 
  read.fasta(file.path(file_location, 
                       "ND4_ALL/ND4.fa"))

ND4_ALL <- 
  add_taxon_info(file.path(file_location, 
                           "ND4_ALL_BatchEntrez_NOSEQ.gb"),
                 ND4_ALL)

ND4_ALL$organism_AccNum <- paste(ND4_ALL$organism,
                                  ND4_ALL$seq.name, 
                                  sep = "_")

dat2fasta(ND4_ALL %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "ND4_ALL/ND4_ALL_named.fasta")
)

write.csv(ND4_ALL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(ND4_ALL$seq.text)),
          file.path(file_location, 
                    "ND4_ALL/ND4_ALL_named_Metadata.csv")
)

##### LONGSEQ #####
ND4_LONGSEQ <- 
  read.fasta(file.path(file_location, 
                       "ND4_LONGSEQ/ND4.fa"))

ND4_LONGSEQ <- 
  add_taxon_info(file.path(file_location, 
                           "ND4_LONGSEQ_BatchEntrez_NOSEQ.gb"),
                 ND4_LONGSEQ)

ND4_LONGSEQ$organism_AccNum <- paste(ND4_LONGSEQ$organism,
                                      ND4_LONGSEQ$seq.name, 
                                      sep = "_")

dat2fasta(ND4_LONGSEQ %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "ND4_LONGSEQ/ND4_LONGSEQ_named.fasta")
)

write.csv(ND4_LONGSEQ %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(ND4_LONGSEQ$seq.text)),
          file.path(file_location, 
                    "ND4_LONGSEQ/ND4_LONGSEQ_named_Metadata.csv")
)

##### FASTA to NEXUS #####
write.nexus.data(read.FASTA(file.path(file_location, 
                                      "ND4_ALL/ND4_ALL_named_ALGN.fasta")), 
                 file.path(file_location, 
                           "ND4_ALL/ND4_ALL_named_ALGN.nex"),
                 interleaved = F)

##### Dendroscope #####
print(paste0(read.csv(file.path(file_location, 
                                "ND4_LONGSEQ/ND4_LONGSEQ_named_Metadata.csv"))$Accession, 
             collapse = "|"))

##### LONGSEQ FINAL #####
ND4_acc_list_longseq_FINAL <- 
  read.csv(file.path(file_location, 
                     "ND4_LONGSEQ/ND4_LONGSEQ_named_Metadata_checked_FINAL.csv"))

# GenBank format file
efetch(ND4_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ND4_LONGSEQ_FINAL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(ND4_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "ND4_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb")
)

# Read in the FASTA file
ND4_LONGSEQ_FINAL <- 
  read.fasta(file.path(file_location, 
                       "ND4_LONGSEQ_FINAL/ND4.fa"))

# Add taxonomic information
ND4_LONGSEQ_FINAL <- 
  add_taxon_info(file.path(file_location, 
                           "ND4_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb"),
                 ND4_LONGSEQ_FINAL,
                 family = F,
                 subfamily = F,
                 subspecies = F)

# Substitute names
# Chimarrogale himalayica
# Merge two Erinaceus species
ND4_LONGSEQ_FINAL$organism <- gsub("Chimarrogale_leander", 
                                   "Chimarrogale_himalayica", 
                                   ND4_LONGSEQ_FINAL$organism)

ND4_LONGSEQ_FINAL$organism <- gsub("Erinaceus_(concolor|europaeus)", 
                                   "Erinaceus_spp", 
                                   ND4_LONGSEQ_FINAL$organism)

ND4_LONGSEQ_FINAL$organism <- gsub("Scapanus_(latimanus|orarius|townsendii)", 
                                   "Scapanus_spp", 
                                   ND4_LONGSEQ_FINAL$organism)

# Write a FASTA file
dat2fasta(ND4_LONGSEQ_FINAL %>%
            select(organism, seq.text) %>%
            rename(seq.name = organism),
          file.path(file_location, 
                    "ND4_LONGSEQ_FINAL/ND4_LONGSEQ_FINAL_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
# The metadata should be the same as ND4_LONGSEQ/ND4_LONGSEQ_named_Metadata_checked_FINAL.csv

write.csv(ND4_LONGSEQ_FINAL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(ND4_LONGSEQ_FINAL$seq.text)),
          file.path(file_location, 
                    "ND4_LONGSEQ_FINAL/ND4_LONGSEQ_FINAL_named_Metadata.csv")
)
