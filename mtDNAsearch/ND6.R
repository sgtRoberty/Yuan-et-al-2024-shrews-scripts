rm(list = ls())
getwd()

##### Load packages #####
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

file_location <- "../GenBankSeqs/ND6"

dir.create(file.path(file_location))
dir.create(file.path(file_location, "ND6_ALL"))
dir.create(file.path(file_location, "ND6_LONGSEQ"))
dir.create(file.path(file_location, "ND6_LONGSEQ_FINAL"))

exclude_terms <- "(scaffold OR predicted OR unverified OR whole genome shotgun sequence)"

# Read in all the living taxon names for GenBank Search
# Generate search term "searchOrganismNames" for GenBank search
soricidLivingTaxa <- read.csv(file.path(file_location_DNA, 
                                        "soricidLivingTaxa_GenBankSearch.csv"))[[1]]

searchOrganismNames <- paste0(soricidLivingTaxa, "[organism]") %>%
  paste(collapse = " OR ") %>%
  trimws()

##### ND6 #####
# NOTE: esearch() function gives an error message. entrez_search() used instead.
ND6_esearch <- entrez_search(
  db = "nucleotide",
  term = paste0("(",
                paste0(subset(mtDNAterms, Locus == "ND6")$Name, 
                       collapse = " OR "),
                ") AND (",
                trimws(searchOrganismNames),
                ") AND (mitochondrion OR mitochondrial) NOT ",
                exclude_terms),
  use_history = TRUE
)

ND6_esearch

##### ALL sequences #####
# Accession number list
efetch(webenv = ND6_esearch[["web_history"]]$WebEnv,
       querykey = ND6_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "acc",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ND6_ALL_AccNum.txt")
)
# GenBank format file
efetch(webenv = ND6_esearch[["web_history"]]$WebEnv,
       querykey = ND6_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ND6_ALL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(webenv = ND6_esearch[["web_history"]]$WebEnv,
       querykey = ND6_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "ND6_ALL_BatchEntrez_NOSEQ.gb")
)

# Read in the accession number list
ND6_acc_list <- read.table(file.path(file_location, 
                                     "ND6_ALL_AccNum.txt"))
ND6_acc_list <- as.character(ND6_acc_list[,1])

##### LONGest SEQuences for new taxa #####
newTaxa <- read.csv(file.path(file_location_DNA, 
                              "soricidLivingTaxa_GenBankSearch_newTaxa.csv"))[[1]]

newTaxaSearchOrganismNames <- paste0(newTaxa, "[organism]") %>%
  paste(collapse = " OR ") %>%
  trimws()

ND6_newTaxa_esearch <- entrez_search(
  db = "nucleotide",
  term = paste0("(",
                paste0(subset(mtDNAterms, Locus == "ND6")$Name, 
                       collapse = " OR "),
                ") AND (",
                trimws(newTaxaSearchOrganismNames),
                ") AND (mitochondrion OR mitochondrial) NOT ",
                exclude_terms),
  use_history = TRUE
)

ND6_newTaxa_esearch

efetch(webenv = ND6_newTaxa_esearch[["web_history"]]$WebEnv,
       querykey = ND6_newTaxa_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "acc",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ND6_newTaxa_AccNum.txt")
)

efetch(webenv = ND6_newTaxa_esearch[["web_history"]]$WebEnv,
       querykey = ND6_newTaxa_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ND6_newTaxa_BatchEntrez.gb")
)

ND6_newTaxa_acc_list <- read.table(file.path(file_location, 
                                             "ND6_newTaxa_AccNum.txt"))
ND6_newTaxa_acc_list <- as.character(ND6_newTaxa_acc_list[,1])

# Find the longest sequence for each species
ND6_newTaxa_acc_list_longseq <- FindLongestSeq(ND6_newTaxa_acc_list)
# Longest sequence metadata
write.csv(ND6_newTaxa_acc_list_longseq, 
          file = file.path(file_location, 
                           "ND6_LONGSEQ_Metadata.csv")
)

ND6_newTaxa_acc_list_longseq <- read.csv(file.path(file_location, 
                                                   "ND6_LONGSEQ_Metadata.csv"))
# Longest sequence accession number list
writeLines(ND6_newTaxa_acc_list_longseq$Accession,
           file.path(file_location, 
                     "ND6_LONGSEQ_AccNum.txt")
)
# GenBank format file
efetch(ND6_newTaxa_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ND6_LONGSEQ_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(ND6_newTaxa_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "ND6_LONGSEQ_BatchEntrez_NOSEQ.gb")
)

##### \biotools\extract_genes.pl used to extract ND6 Read README_ALL.txt and README_LONGSEQ.txt for further notes. #####

##### ALL #####
ND6_ALL <- 
  read.fasta(file.path(file_location, 
                       "ND6_ALL/ND6.fa"))

ND6_ALL <- 
  add_taxon_info(file.path(file_location, 
                           "ND6_ALL_BatchEntrez_NOSEQ.gb"),
                 ND6_ALL)

ND6_ALL$organism_AccNum <- paste(ND6_ALL$organism,
                                 ND6_ALL$seq.name, 
                                 sep = "_")

dat2fasta(ND6_ALL %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "ND6_ALL/ND6_ALL_named.fasta")
)

write.csv(ND6_ALL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(ND6_ALL$seq.text)),
          file.path(file_location, 
                    "ND6_ALL/ND6_ALL_named_Metadata.csv")
)

##### LONGSEQ #####
ND6_LONGSEQ <- 
  read.fasta(file.path(file_location, 
                       "ND6_LONGSEQ/ND6.fa"))

ND6_LONGSEQ <- 
  add_taxon_info(file.path(file_location, 
                           "ND6_LONGSEQ_BatchEntrez_NOSEQ.gb"),
                 ND6_LONGSEQ)

ND6_LONGSEQ$organism_AccNum <- paste(ND6_LONGSEQ$organism,
                                     ND6_LONGSEQ$seq.name, 
                                     sep = "_")

dat2fasta(ND6_LONGSEQ %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "ND6_LONGSEQ/ND6_LONGSEQ_named.fasta")
)

write.csv(ND6_LONGSEQ %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(ND6_LONGSEQ$seq.text)),
          file.path(file_location, 
                    "ND6_LONGSEQ/ND6_LONGSEQ_named_Metadata.csv")
)

##### FASTA to NEXUS #####
write.nexus.data(read.FASTA(file.path(file_location, 
                                      "ND6_ALL/ND6_ALL_named_ALGN.fasta")), 
                 file.path(file_location, 
                           "ND6_ALL/ND6_ALL_named_ALGN.nex"),
                 interleaved = F)

##### Dendroscope #####
print(paste0(read.csv(file.path(file_location, 
                                "ND6_LONGSEQ/ND6_LONGSEQ_named_Metadata.csv"))$Accession, 
             collapse = "|"))

##### LONGSEQ FINAL #####
ND6_acc_list_longseq_FINAL <- 
  read.csv(file.path(file_location, 
                     "ND6_LONGSEQ/ND6_LONGSEQ_named_Metadata_checked_FINAL.csv"))

# GenBank format file
efetch(ND6_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "ND6_LONGSEQ_FINAL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(ND6_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "ND6_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb")
)

# Read in the FASTA file
ND6_LONGSEQ_FINAL <- 
  read.fasta(file.path(file_location, 
                       "ND6_LONGSEQ_FINAL/ND6.fa"))

# Add taxonomic information
ND6_LONGSEQ_FINAL <- 
  add_taxon_info(file.path(file_location, 
                           "ND6_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb"),
                 ND6_LONGSEQ_FINAL,
                 family = F,
                 subfamily = F,
                 subspecies = F)

# Substitute names
# Chimarrogale himalayica
# Merge two Erinaceus species
ND6_LONGSEQ_FINAL$organism <- gsub("Chimarrogale_leander", 
                                   "Chimarrogale_himalayica", 
                                   ND6_LONGSEQ_FINAL$organism)

ND6_LONGSEQ_FINAL$organism <- gsub("Erinaceus_(concolor|europaeus)", 
                                   "Erinaceus_spp", 
                                   ND6_LONGSEQ_FINAL$organism)

ND6_LONGSEQ_FINAL$organism <- gsub("Scapanus_(latimanus|orarius|townsendii)", 
                                   "Scapanus_spp", 
                                   ND6_LONGSEQ_FINAL$organism)


# Write a FASTA file
dat2fasta(ND6_LONGSEQ_FINAL %>%
            select(organism, seq.text) %>%
            rename(seq.name = organism),
          file.path(file_location, 
                    "ND6_LONGSEQ_FINAL/ND6_LONGSEQ_FINAL_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
# The metadata should be the same as ND6_LONGSEQ/ND6_LONGSEQ_named_Metadata_checked_FINAL.csv

write.csv(ND6_LONGSEQ_FINAL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(ND6_LONGSEQ_FINAL$seq.text)),
          file.path(file_location, 
                    "ND6_LONGSEQ_FINAL/ND6_LONGSEQ_FINAL_named_Metadata.csv")
)
