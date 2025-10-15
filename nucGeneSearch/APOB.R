rm(list = ls())

### Load packages ###
library(ape)
library(phylotools)
library(reutils)
library(AnnotationBustR)
library(RCurl)
library(read.gb)

library(readr)
library(tidyr)
library(dplyr)
library(stringr)
library(purrr)

file_location <- "../GenBankSeqs/nucGenes/APOB"

dir.create(file.path(file_location))
dir.create(file.path(file_location, "APOB_ALL"))
dir.create(file.path(file_location, "APOB_LONGSEQ"))
dir.create(file.path(file_location, "APOB_LONGSEQ_FINAL"))

exclude_terms <- "(scaffold OR predicted OR unverified OR whole genome shotgun sequence)"

##### nucGeneTerms.csv #####
nucGeneTerms <- read.csv(file.path(file_location_DNA, 
                                   "nucGenBankHits/nucGeneTerms.csv"))

# Read in all the living taxon names for GenBank Search
# Generate search term "searchOrganismNames" for GenBank search
soricidLivingTaxa <- read.csv(file.path(file_location_DNA, 
                                        "soricidLivingTaxa_GenBankSearch.csv"))[[1]]

searchOrganismNames <- paste0(soricidLivingTaxa, "[organism]") %>%
  paste(collapse = " OR ") %>%
  trimws()

##### APOB #####
APOB_esearch <- esearch(
  db = "nucleotide",
  term = paste0("(",
                paste0(subset(nucGeneTerms, Locus == "APOB")$Name, 
                       collapse = " OR "),
                ") AND (",
                trimws(searchOrganismNames),
                ") NOT (mitochondrion OR mitochondrial) NOT ",
                exclude_terms),
  retmax = 6000,
  usehistory = T
)

APOB_esearch

##### ALL #####
# Accession number list
efetch(APOB_esearch,
       db = "nuccore",
       rettype = "acc",
       retmode = "text",
       outfile = file.path(file_location, 
                           "APOB_ALL_AccNum.txt")
)
# GenBank format file
efetch(APOB_esearch,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "APOB_ALL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(APOB_esearch,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "APOB_ALL_BatchEntrez_NOSEQ.gb")
)
# Download CDSs as a FASTA file
efetch(APOB_esearch,
       db = "nuccore",
       rettype = "fasta_cds_na",
       retmode = "text",
       outfile = file.path(file_location, 
                           "APOB_ALL_BatchEntrez.fasta")
)


# Add taxonomic information
APOB_ALL <- 
  read.fasta(file.path(file_location, 
                       "APOB_ALL_BatchEntrez.fasta"))

APOB_ALL <- process_gbfasta(APOB_ALL)

APOB_ALL <- 
  add_taxon_info(file.path(file_location, 
                           "APOB_ALL_BatchEntrez_NOSEQ.gb"),
                 APOB_ALL)

# Filter out non-desirable sequences
table(APOB_ALL$gene)
table(APOB_ALL$protein)

# Add a new column "organism_AccNum"
APOB_ALL$organism_AccNum <- paste(APOB_ALL$organism,
                                           APOB_ALL$seq.name, 
                                           sep = "_")

# Write a FASTA file
dat2fasta(APOB_ALL %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "APOB_ALL/APOB_ALL_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
write.csv(APOB_ALL %>%
              select(organism, seq.name) %>%
              rename(Species = organism, Accession = seq.name) %>%
              mutate(Length = nchar(APOB_ALL$seq.text)),
            file.path(file_location, 
                      "APOB_ALL/APOB_ALL_named_Metadata.csv")
)

##### LONGSEQ #####
# Read in all the accession numbers, with undesirable sequences excluded
APOB_ALL_Metadata <- read.csv(file.path(file_location, 
                                          "APOB_ALL/APOB_ALL_named_Metadata.csv"))

APOB_acc_list_longseq <- FindLongestSeq(APOB_ALL_Metadata$Accession)

write.csv(APOB_acc_list_longseq, 
            file = file.path(file_location, 
                             "APOB_LONGSEQ_Metadata.csv")
)

APOB_acc_list_longseq <- read.csv(file.path(file_location, 
                                              "APOB_LONGSEQ_Metadata.csv"))

# Accession number list
writeLines(APOB_acc_list_longseq$Accession,
           file.path(file_location, 
                     "APOB_LONGSEQ_AccNum.txt")
)
# GenBank format file
efetch(APOB_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "APOB_LONGSEQ_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(APOB_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "APOB_LONGSEQ_BatchEntrez_NOSEQ.gb")
)
# Download CDSs as a FASTA file
efetch(APOB_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "fasta_cds_na",
       retmode = "text",
       outfile = file.path(file_location, 
                           "APOB_LONGSEQ_BatchEntrez.fasta")
)

# Add taxonomic information
APOB_LONGSEQ <- 
  read.fasta(file.path(file_location, 
                       "APOB_LONGSEQ_BatchEntrez.fasta"))

APOB_LONGSEQ <- process_gbfasta(APOB_LONGSEQ)

APOB_LONGSEQ <- 
  add_taxon_info(file.path(file_location, 
                           "APOB_LONGSEQ_BatchEntrez_NOSEQ.gb"),
                 APOB_LONGSEQ)

# Add a new column "organism_AccNum"
APOB_LONGSEQ$organism_AccNum <- paste(APOB_LONGSEQ$organism,
                                               APOB_LONGSEQ$AccNum, 
                                               sep = "_")

# Write a FASTA file
dat2fasta(APOB_LONGSEQ %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "APOB_LONGSEQ/APOB_LONGSEQ_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
write.csv(APOB_LONGSEQ %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(APOB_LONGSEQ$seq.text)),
          file.path(file_location, 
                    "APOB_LONGSEQ/APOB_LONGSEQ_named_Metadata.csv")
)

##### FASTA to NEXUS #####
write.nexus.data(read.FASTA(file.path(file_location,
                                      "APOB_ALL/APOB_ALL_named_ALGN.fasta")), 
                 file.path(file_location, 
                           "APOB_ALL/APOB_ALL_named_ALGN.nex"),
                 interleaved = F)

##### Dendroscope #####
print(paste0(read.csv(file.path(file_location, 
                                "APOB_LONGSEQ/APOB_LONGSEQ_named_Metadata.csv"))$Accession, 
             collapse = "|"))

##### LONGSEQ FINAL #####
APOB_acc_list_longseq_FINAL <- 
  read.csv(file.path(file_location, 
                     "APOB_LONGSEQ/APOB_LONGSEQ_named_Metadata_checked_FINAL.csv"))

# GenBank format file
efetch(APOB_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "APOB_LONGSEQ_FINAL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(APOB_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "APOB_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb")
)
# Download CDSs as a FASTA file
efetch(APOB_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "fasta_cds_na",
       retmode = "text",
       outfile = file.path(file_location, 
                           "APOB_LONGSEQ_FINAL_BatchEntrez.fasta")
)

# Read in the FASTA file
APOB_LONGSEQ_FINAL <- 
  read.fasta(file.path(file_location, 
                       "APOB_LONGSEQ_FINAL_BatchEntrez.fasta"))

APOB_LONGSEQ_FINAL <- process_gbfasta(APOB_LONGSEQ_FINAL)

# Add taxonomic information
APOB_LONGSEQ_FINAL <- 
  add_taxon_info(file.path(file_location, 
                           "APOB_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb"),
                 APOB_LONGSEQ_FINAL,
                 family = F,
                 subfamily = F,
                 subspecies = F)

# Substitute names
# Chimarrogale himalayica
# Merge two Erinaceus species
APOB_LONGSEQ_FINAL$organism <- gsub("Chimarrogale_leander", 
                                   "Chimarrogale_himalayica", 
                                   APOB_LONGSEQ_FINAL$organism)

APOB_LONGSEQ_FINAL$organism <- gsub("Erinaceus_(concolor|europaeus)", 
                                    "Erinaceus_spp", 
                                    APOB_LONGSEQ_FINAL$organism)

APOB_LONGSEQ_FINAL$organism <- gsub("Scapanus_(latimanus|orarius|townsendii)", 
                                   "Scapanus_spp", 
                                   APOB_LONGSEQ_FINAL$organism)

# Write a FASTA file
dat2fasta(APOB_LONGSEQ_FINAL %>%
            select(organism, seq.text) %>%
            rename(seq.name = organism),
          file.path(file_location, 
                    "APOB_LONGSEQ_FINAL/APOB_LONGSEQ_FINAL_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
# The metadata should be the same as APOB_LONGSEQ/APOB_LONGSEQ_named_Metadata_checked_FINAL.csv
write.csv(APOB_LONGSEQ_FINAL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(APOB_LONGSEQ_FINAL$seq.text)),
          file.path(file_location, 
                    "APOB_LONGSEQ_FINAL/APOB_LONGSEQ_FINAL_named_Metadata.csv")
)
