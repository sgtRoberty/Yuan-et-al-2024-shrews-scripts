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

file_location <- "../GenBankSeqs/COX2"

dir.create(file.path(file_location))
dir.create(file.path(file_location, "COX2_ALL"))
dir.create(file.path(file_location, "COX2_LONGSEQ"))
dir.create(file.path(file_location, "COX2_LONGSEQ_FINAL"))

exclude_terms <- "(scaffold OR predicted OR unverified OR whole genome shotgun sequence)"

# Read in all the living taxon names for GenBank Search
# Generate search term "searchOrganismNames" for GenBank search
soricidLivingTaxa <- read.csv(file.path(file_location_DNA, 
                                        "soricidLivingTaxa_GenBankSearch.csv"))[[1]]

searchOrganismNames <- paste0(soricidLivingTaxa, "[organism]") %>%
  paste(collapse = " OR ") %>%
  trimws()

##### COX2 #####
# NOTE: esearch() function gives an error message. entrez_search() used instead.
COX2_esearch <- entrez_search(
  db = "nucleotide",
  term = paste0("(",
                paste0(subset(mtDNAterms, Locus == "COII")$Name, 
                       collapse = " OR "),
                ") AND (",
                trimws(searchOrganismNames),
                ") AND (mitochondrion OR mitochondrial) NOT ",
                exclude_terms),
  use_history = TRUE
)

COX2_esearch

##### ALL sequences #####
# Accession number list
efetch(webenv = COX2_esearch[["web_history"]]$WebEnv,
       querykey = COX2_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "acc",
       retmode = "text",
       outfile = file.path(file_location, 
                           "COX2_ALL_AccNum.txt")
)
# GenBank format file
efetch(webenv = COX2_esearch[["web_history"]]$WebEnv,
       querykey = COX2_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "COX2_ALL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(webenv = COX2_esearch[["web_history"]]$WebEnv,
       querykey = COX2_esearch[["web_history"]]$QueryKey,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "COX2_ALL_BatchEntrez_NOSEQ.gb")
)

# Read in the accession number list
COX2_acc_list <- read.table(file.path(file_location, 
                                      "COX2_ALL_AccNum.txt"))
COX2_acc_list <- as.character(COX2_acc_list[,1])

##### LONGest SEQuences #####
# Find the longest sequence for each species
COX2_acc_list_longseq <- FindLongestSeq(COX2_acc_list) 
# Longest sequence metadata
write.csv(COX2_acc_list_longseq, 
          file = file.path(file_location, 
                           "COX2_LONGSEQ_Metadata.csv")
)

COX2_acc_list_longseq <- read.csv(file.path(file_location, 
                                            "COX2_LONGSEQ_Metadata.csv"))
# Longest sequence accession number list
writeLines(COX2_acc_list_longseq$Accession,
           file.path(file_location, 
                     "COX2_LONGSEQ_AccNum.txt")
)
# GenBank format file
efetch(COX2_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "COX2_LONGSEQ_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(COX2_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "COX2_LONGSEQ_BatchEntrez_NOSEQ.gb")
)

##### \biotools\extract_genes.pl used to extract COX2 Read README_ALL.txt and README_LONGSEQ.txt for further notes. #####

##### ALL #####
COX2_ALL <- 
  read.fasta(file.path(file_location, 
                       "COX2_ALL/COX2.fa"))

COX2_ALL <- 
  add_taxon_info(file.path(file_location, 
                           "COX2_ALL_BatchEntrez_NOSEQ.gb"),
                 COX2_ALL)

COX2_ALL$organism_AccNum <- paste(COX2_ALL$organism,
                                  COX2_ALL$seq.name, 
                                  sep = "_")

dat2fasta(COX2_ALL %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "COX2_ALL/COX2_ALL_named.fasta")
)

write.csv(COX2_ALL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(COX2_ALL$seq.text)),
          file.path(file_location, 
                    "COX2_ALL/COX2_ALL_named_Metadata.csv")
)

##### LONGSEQ #####
COX2_LONGSEQ <- 
  read.fasta(file.path(file_location, 
                       "COX2_LONGSEQ/COX2.fa"))

COX2_LONGSEQ <- 
  add_taxon_info(file.path(file_location, 
                           "COX2_LONGSEQ_BatchEntrez_NOSEQ.gb"),
                 COX2_LONGSEQ)

COX2_LONGSEQ$organism_AccNum <- paste(COX2_LONGSEQ$organism,
                                      COX2_LONGSEQ$seq.name, 
                                      sep = "_")

dat2fasta(COX2_LONGSEQ %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "COX2_LONGSEQ/COX2_LONGSEQ_named.fasta")
)

write.csv(COX2_LONGSEQ %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(COX2_LONGSEQ$seq.text)),
          file.path(file_location, 
                    "COX2_LONGSEQ/COX2_LONGSEQ_named_Metadata.csv")
)

##### FASTA to NEXUS #####
write.nexus.data(read.FASTA(file.path(file_location, 
                                      "COX2_ALL/COX2_ALL_named_ALGN.fasta")), 
                 file.path(file_location, 
                           "COX2_ALL/COX2_ALL_named_ALGN.nex"),
                 interleaved = F)

##### Dendroscope #####
print(paste0(read.csv(file.path(file_location, 
                                "COX2_LONGSEQ/COX2_LONGSEQ_named_Metadata.csv"))$Accession, 
             collapse = "|"))

##### LONGSEQ FINAL #####
COX2_acc_list_longseq_FINAL <- 
  read.csv(file.path(file_location, 
                     "COX2_LONGSEQ/COX2_LONGSEQ_named_Metadata_checked_FINAL.csv"))

# GenBank format file
efetch(COX2_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "COX2_LONGSEQ_FINAL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(COX2_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "COX2_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb")
)

# Read in the FASTA file
COX2_LONGSEQ_FINAL <- 
  read.fasta(file.path(file_location, 
                       "COX2_LONGSEQ_FINAL/COX2.fa"))

# Add taxonomic information
COX2_LONGSEQ_FINAL <- 
  add_taxon_info(file.path(file_location, 
                           "COX2_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb"),
                 COX2_LONGSEQ_FINAL,
                 family = F,
                 subfamily = F,
                 subspecies = F)

# Substitute names
# Chimarrogale himalayica
# Merge two Erinaceus species
COX2_LONGSEQ_FINAL$organism <- gsub("Chimarrogale_leander", 
                                    "Chimarrogale_himalayica", 
                                    COX2_LONGSEQ_FINAL$organism)

COX2_LONGSEQ_FINAL$organism <- gsub("Erinaceus_(concolor|europaeus)", 
                                    "Erinaceus_spp", 
                                    COX2_LONGSEQ_FINAL$organism)

COX2_LONGSEQ_FINAL$organism <- gsub("Scapanus_(latimanus|orarius|townsendii)", 
                                    "Scapanus_spp", 
                                    COX2_LONGSEQ_FINAL$organism)

# Write a FASTA file
dat2fasta(COX2_LONGSEQ_FINAL %>%
            select(organism, seq.text) %>%
            rename(seq.name = organism),
          file.path(file_location, 
                    "COX2_LONGSEQ_FINAL/COX2_LONGSEQ_FINAL_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
# The metadata should be the same as COX2_LONGSEQ/COX2_LONGSEQ_named_Metadata_checked_FINAL.csv

write.csv(COX2_LONGSEQ_FINAL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(COX2_LONGSEQ_FINAL$seq.text)),
          file.path(file_location, 
                    "COX2_LONGSEQ_FINAL/COX2_LONGSEQ_FINAL_named_Metadata.csv")
)
