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

file_location <- "../GenBankSeqs/nucGenes/BDNF"

dir.create(file.path(file_location))
dir.create(file.path(file_location, "BDNF_ALL"))
dir.create(file.path(file_location, "BDNF_LONGSEQ"))
dir.create(file.path(file_location, "BDNF_LONGSEQ_FINAL"))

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

##### BDNF #####
BDNF_esearch <- esearch(
  db = "nucleotide",
  term = paste0("(",
                paste0(subset(nucGeneTerms, Locus == "BDNF")$Name, 
                       collapse = " OR "),
                ") AND (",
                trimws(searchOrganismNames),
                ") NOT (mitochondrion OR mitochondrial) NOT ",
                exclude_terms),
  retmax = 6000,
  usehistory = T
)

BDNF_esearch

##### ALL #####
# Accession number list
efetch(BDNF_esearch,
       db = "nuccore",
       rettype = "acc",
       retmode = "text",
       outfile = file.path(file_location, 
                           "BDNF_ALL_AccNum.txt")
)
# GenBank format file
efetch(BDNF_esearch,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "BDNF_ALL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(BDNF_esearch,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "BDNF_ALL_BatchEntrez_NOSEQ.gb")
)
# Download CDSs as a FASTA file
efetch(BDNF_esearch,
       db = "nuccore",
       rettype = "fasta_cds_na",
       retmode = "text",
       outfile = file.path(file_location, 
                           "BDNF_ALL_BatchEntrez.fasta")
)


# Add taxonomic information
BDNF_ALL <- 
  read.fasta(file.path(file_location, 
                       "BDNF_ALL_BatchEntrez.fasta"))

BDNF_ALL <- process_gbfasta(BDNF_ALL)

BDNF_ALL <- 
  add_taxon_info(file.path(file_location, 
                           "BDNF_ALL_BatchEntrez_NOSEQ.gb"),
                 BDNF_ALL)

# Filter out non-desirable sequences
table(BDNF_ALL$gene)
table(BDNF_ALL$protein)

# Add a new column "organism_AccNum"
BDNF_ALL$organism_AccNum <- paste(BDNF_ALL$organism,
                                  BDNF_ALL$seq.name, 
                                  sep = "_")

# Write a FASTA file
dat2fasta(BDNF_ALL %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "BDNF_ALL/BDNF_ALL_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
write.csv(BDNF_ALL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(BDNF_ALL$seq.text)),
          file.path(file_location, 
                    "BDNF_ALL/BDNF_ALL_named_Metadata.csv")
)

##### LONGSEQ #####
# Read in all the accession numbers, with undesirable sequences excluded
BDNF_ALL_Metadata <- read.csv(file.path(file_location, 
                                        "BDNF_ALL/BDNF_ALL_named_Metadata.csv"))

BDNF_acc_list_longseq <- FindLongestSeq(BDNF_ALL_Metadata$Accession)

write.csv(BDNF_acc_list_longseq, 
          file = file.path(file_location, 
                           "BDNF_LONGSEQ_Metadata.csv")
)

BDNF_acc_list_longseq <- read.csv(file.path(file_location, 
                                            "BDNF_LONGSEQ_Metadata.csv"))

# Accession number list
writeLines(BDNF_acc_list_longseq$Accession,
           file.path(file_location, 
                     "BDNF_LONGSEQ_AccNum.txt")
)
# GenBank format file
efetch(BDNF_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "BDNF_LONGSEQ_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(BDNF_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "BDNF_LONGSEQ_BatchEntrez_NOSEQ.gb")
)
# Download CDSs as a FASTA file
efetch(BDNF_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "fasta_cds_na",
       retmode = "text",
       outfile = file.path(file_location, 
                           "BDNF_LONGSEQ_BatchEntrez.fasta")
)

# Add taxonomic information
BDNF_LONGSEQ <- 
  read.fasta(file.path(file_location, 
                       "BDNF_LONGSEQ_BatchEntrez.fasta"))

BDNF_LONGSEQ <- process_gbfasta(BDNF_LONGSEQ)

BDNF_LONGSEQ <- 
  add_taxon_info(file.path(file_location, 
                           "BDNF_LONGSEQ_BatchEntrez_NOSEQ.gb"),
                 BDNF_LONGSEQ)

# Add a new column "organism_AccNum"
BDNF_LONGSEQ$organism_AccNum <- paste(BDNF_LONGSEQ$organism,
                                      BDNF_LONGSEQ$AccNum, 
                                      sep = "_")

# Write a FASTA file
dat2fasta(BDNF_LONGSEQ %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "BDNF_LONGSEQ/BDNF_LONGSEQ_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
write.csv(BDNF_LONGSEQ %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(BDNF_LONGSEQ$seq.text)),
          file.path(file_location, 
                    "BDNF_LONGSEQ/BDNF_LONGSEQ_named_Metadata.csv")
)

##### FASTA to NEXUS #####
write.nexus.data(read.FASTA(file.path(file_location,
                                      "BDNF_ALL/BDNF_ALL_named_ALGN.fasta")), 
                 file.path(file_location, 
                           "BDNF_ALL/BDNF_ALL_named_ALGN.nex"),
                 interleaved = F)

##### Dendroscope #####
print(paste0(read.csv(file.path(file_location, 
                                "BDNF_LONGSEQ/BDNF_LONGSEQ_named_Metadata.csv"))$Accession, 
             collapse = "|"))

##### LONGSEQ FINAL #####
BDNF_acc_list_longseq_FINAL <- 
  read.csv(file.path(file_location, 
                     "BDNF_LONGSEQ/BDNF_LONGSEQ_named_Metadata_checked_FINAL.csv"))

# GenBank format file
efetch(BDNF_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "BDNF_LONGSEQ_FINAL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(BDNF_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "BDNF_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb")
)
# Download CDSs as a FASTA file
efetch(BDNF_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "fasta_cds_na",
       retmode = "text",
       outfile = file.path(file_location, 
                           "BDNF_LONGSEQ_FINAL_BatchEntrez.fasta")
)

# Read in the FASTA file
BDNF_LONGSEQ_FINAL <- 
  read.fasta(file.path(file_location, 
                       "BDNF_LONGSEQ_FINAL_BatchEntrez.fasta"))

BDNF_LONGSEQ_FINAL <- process_gbfasta(BDNF_LONGSEQ_FINAL)

# Add taxonomic information
BDNF_LONGSEQ_FINAL <- 
  add_taxon_info(file.path(file_location, 
                           "BDNF_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb"),
                 BDNF_LONGSEQ_FINAL,
                 family = F,
                 subfamily = F,
                 subspecies = F)

# Substitute names
# Chimarrogale himalayica
# Merge two Erinaceus species
BDNF_LONGSEQ_FINAL$organism <- gsub("Chimarrogale_leander", 
                                    "Chimarrogale_himalayica", 
                                    BDNF_LONGSEQ_FINAL$organism)

BDNF_LONGSEQ_FINAL$organism <- gsub("Erinaceus_(concolor|europaeus)", 
                                    "Erinaceus_spp", 
                                    BDNF_LONGSEQ_FINAL$organism)

BDNF_LONGSEQ_FINAL$organism <- gsub("Scapanus_(latimanus|orarius|townsendii)", 
                                    "Scapanus_spp", 
                                    BDNF_LONGSEQ_FINAL$organism)

# Write a FASTA file
dat2fasta(BDNF_LONGSEQ_FINAL %>%
            select(organism, seq.text) %>%
            rename(seq.name = organism),
          file.path(file_location, 
                    "BDNF_LONGSEQ_FINAL/BDNF_LONGSEQ_FINAL_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
# The metadata should be the same as BDNF_LONGSEQ/BDNF_LONGSEQ_named_Metadata_checked_FINAL.csv
write.csv(BDNF_LONGSEQ_FINAL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(BDNF_LONGSEQ_FINAL$seq.text)),
          file.path(file_location, 
                    "BDNF_LONGSEQ_FINAL/BDNF_LONGSEQ_FINAL_named_Metadata.csv")
)
