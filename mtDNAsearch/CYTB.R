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

file_location <- "../GenBankSeqs/CYTB"

dir.create(file.path(file_location))
dir.create(file.path(file_location, "CYTB_ALL"))
dir.create(file.path(file_location, "CYTB_LONGSEQ"))
dir.create(file.path(file_location, "CYTB_LONGSEQ_FINAL"))

exclude_terms <- "(scaffold OR predicted OR unverified OR whole genome shotgun sequence)"

# Read in all the living taxon names for GenBank Search
# Generate search term "searchOrganismNames" for GenBank search
soricidLivingTaxa <- read.csv(file.path(file_location_DNA, 
                                        "soricidLivingTaxa_GenBankSearch.csv"))[[1]]

searchOrganismNames <- paste0(soricidLivingTaxa, "[organism]") %>%
  paste(collapse = " OR ") %>%
  trimws()

##### CYTB #####
CYTB_esearch <- esearch(
  db = "nucleotide",
  term = paste0("(",
                paste0(subset(mtDNAterms, Locus == "CYTB")$Name, 
                       collapse = " OR "), 
                ") AND (",
                trimws(searchOrganismNames),
                ") AND (mitochondrion OR mitochondrial) NOT ",
                exclude_terms),
  retmax = 6000,
  usehistory = T
)

CYTB_esearch

##### ALL sequences #####
# Accession number list
efetch(CYTB_esearch,
       db = "nuccore",
       rettype = "acc",
       retmode = "text",
       outfile = file.path(file_location, 
                           "CYTB_ALL_AccNum.txt")
)
# GenBank format file
efetch(CYTB_esearch,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "CYTB_ALL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(CYTB_esearch,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "CYTB_ALL_BatchEntrez_NOSEQ.gb")
)

# Read in the accession number list
CYTB_acc_list <- read.table(file.path(file_location, 
                                          "CYTB_ALL_AccNum.txt"))
CYTB_acc_list <- as.character(CYTB_acc_list[,1])

##### LONGest SEQuences #####
# Find the longest sequence for each species
CYTB_acc_list_longseq <- FindLongestSeq(CYTB_acc_list) 
# Longest sequence metadata
write.csv(CYTB_acc_list_longseq, 
          file = file.path(file_location, 
                           "CYTB_LONGSEQ_Metadata.csv")
)

CYTB_acc_list_longseq <- read.csv(file.path(file_location, 
                                                "CYTB_LONGSEQ_Metadata.csv"))
# Longest sequence accession number list
writeLines(CYTB_acc_list_longseq$Accession,
           file.path(file_location, 
                     "CYTB_LONGSEQ_AccNum.txt")
)
# GenBank format file
efetch(CYTB_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "CYTB_LONGSEQ_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(CYTB_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "CYTB_LONGSEQ_BatchEntrez_NOSEQ.gb")
)

##### \biotools\extract_genes.pl used to extract CTYB. Read README_ALL.txt and README_LONGSEQ.txt for further notes. #####

##### ALL #####
CYTB_ALL <- 
  read.fasta(file.path(file_location, 
                       "CYTB_ALL/CYTB.fa"))

CYTB_ALL <- 
  add_taxon_info(file.path(file_location, 
                           "CYTB_ALL_BatchEntrez_NOSEQ.gb"),
                 CYTB_ALL)

CYTB_ALL$organism_AccNum <- paste(CYTB_ALL$organism,
                                      CYTB_ALL$seq.name, 
                                      sep = "_")

dat2fasta(CYTB_ALL %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "CYTB_ALL/CYTB_ALL_named.fasta")
)

write.csv(CYTB_ALL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(CYTB_ALL$seq.text)),
          file.path(file_location, 
                    "CYTB_ALL/CYTB_ALL_named_Metadata.csv")
)

##### LONGSEQ #####
CYTB_LONGSEQ <- 
  read.fasta(file.path(file_location, 
                       "CYTB_LONGSEQ/CYTB.fa"))

CYTB_LONGSEQ <- 
  add_taxon_info(file.path(file_location, 
                           "CYTB_LONGSEQ_BatchEntrez_NOSEQ.gb"),
                 CYTB_LONGSEQ)

CYTB_LONGSEQ$organism_AccNum <- paste(CYTB_LONGSEQ$organism,
                                          CYTB_LONGSEQ$seq.name, 
                                          sep = "_")

dat2fasta(CYTB_LONGSEQ %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "CYTB_LONGSEQ/CYTB_LONGSEQ_named.fasta")
)

write.csv(CYTB_LONGSEQ %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(CYTB_LONGSEQ$seq.text)),
          file.path(file_location, 
                    "CYTB_LONGSEQ/CYTB_LONGSEQ_named_Metadata.csv")
)

##### FASTA to NEXUS #####
write.nexus.data(read.FASTA(file.path(file_location, 
                                      "CYTB_ALL/CYTB_ALL_named_ALGN.fasta")), 
                 file.path(file_location, 
                           "CYTB_ALL/CYTB_ALL_named_ALGN.nex"),
                 interleaved = F)

##### Dendroscope #####
print(paste0(read.csv(file.path(file_location, 
                                "CYTB_LONGSEQ/CYTB_LONGSEQ_named_Metadata.csv"))$Accession, 
             collapse = "|"))

##### LONGSEQ FINAL #####
CYTB_acc_list_longseq_FINAL <- 
  read.csv(file.path(file_location, 
                     "CYTB_LONGSEQ/CYTB_LONGSEQ_named_Metadata_checked_FINAL.csv"))

# GenBank format file
efetch(CYTB_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "CYTB_LONGSEQ_FINAL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(CYTB_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "CYTB_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb")
)

# Read in the FASTA file
CYTB_LONGSEQ_FINAL <- 
  read.fasta(file.path(file_location, 
                       "CYTB_LONGSEQ_FINAL/CYTB.fa"))

# Add taxonomic information
CYTB_LONGSEQ_FINAL <- 
  add_taxon_info(file.path(file_location, 
                           "CYTB_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb"),
                 CYTB_LONGSEQ_FINAL,
                 family = F,
                 subfamily = F,
                 subspecies = F)

# Substitute names
# Chimarrogale himalayica
# Merge two Erinaceus species
CYTB_LONGSEQ_FINAL$organism <- gsub("Chimarrogale_leander", 
                                    "Chimarrogale_himalayica", 
                                    CYTB_LONGSEQ_FINAL$organism)

CYTB_LONGSEQ_FINAL$organism <- gsub("Erinaceus_(concolor|europaeus)", 
                                    "Erinaceus_spp", 
                                    CYTB_LONGSEQ_FINAL$organism)

CYTB_LONGSEQ_FINAL$organism <- gsub("Scapanus_(latimanus|orarius|townsendii)", 
                                    "Scapanus_spp", 
                                    CYTB_LONGSEQ_FINAL$organism)

# Write a FASTA file
dat2fasta(CYTB_LONGSEQ_FINAL %>%
            select(organism, seq.text) %>%
            rename(seq.name = organism),
          file.path(file_location, 
                    "CYTB_LONGSEQ_FINAL/CYTB_LONGSEQ_FINAL_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
# The metadata should be the same as CYTB_LONGSEQ/CYTB_LONGSEQ_named_Metadata_checked_FINAL.csv

write.csv(CYTB_LONGSEQ_FINAL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(CYTB_LONGSEQ_FINAL$seq.text)),
          file.path(file_location, 
                    "CYTB_LONGSEQ_FINAL/CYTB_LONGSEQ_FINAL_named_Metadata.csv")
)
