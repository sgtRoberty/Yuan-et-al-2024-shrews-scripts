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

file_location <- "../GenBankSeqs/nucGenes/GHR"

dir.create(file.path(file_location))
dir.create(file.path(file_location, "GHR_ALL"))
dir.create(file.path(file_location, "GHR_LONGSEQ"))
dir.create(file.path(file_location, "GHR_LONGSEQ_FINAL"))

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

##### GHR #####
GHR_esearch <- esearch(
  db = "nucleotide",
  term = paste0("(",
                paste0(subset(nucGeneTerms, Locus == "GHR")$Name, 
                       collapse = " OR "),
                ") AND (",
                trimws(searchOrganismNames),
                ") NOT (mitochondrion OR mitochondrial) NOT ",
                exclude_terms),
  retmax = 6000,
  usehistory = T
)

GHR_esearch

##### ALL #####
# Accession number list
efetch(GHR_esearch,
       db = "nuccore",
       rettype = "acc",
       retmode = "text",
       outfile = file.path(file_location, 
                           "GHR_ALL_AccNum.txt")
)
# GenBank format file
efetch(GHR_esearch,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "GHR_ALL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(GHR_esearch,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "GHR_ALL_BatchEntrez_NOSEQ.gb")
)
# Download CDSs as a FASTA file
efetch(GHR_esearch,
       db = "nuccore",
       rettype = "fasta_cds_na",
       retmode = "text",
       outfile = file.path(file_location, 
                           "GHR_ALL_BatchEntrez.fasta")
)


# Add taxonomic information
GHR_ALL <- 
  read.fasta(file.path(file_location, 
                       "GHR_ALL_BatchEntrez.fasta"))

GHR_ALL <- process_gbfasta(GHR_ALL)

GHR_ALL <- 
  add_taxon_info(file.path(file_location, 
                           "GHR_ALL_BatchEntrez_NOSEQ.gb"),
                 GHR_ALL)

# Filter out non-desirable sequences
table(GHR_ALL$gene)
table(GHR_ALL$protein)

# Add a new column "organism_AccNum"
GHR_ALL$organism_AccNum <- paste(GHR_ALL$organism,
                                  GHR_ALL$seq.name, 
                                  sep = "_")

# Write a FASTA file
dat2fasta(GHR_ALL %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "GHR_ALL/GHR_ALL_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
write.csv(GHR_ALL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(GHR_ALL$seq.text)),
          file.path(file_location, 
                    "GHR_ALL/GHR_ALL_named_Metadata.csv")
)

##### LONGSEQ #####
# Read in all the accession numbers, with undesirable sequences excluded
GHR_ALL_Metadata <- read.csv(file.path(file_location, 
                                        "GHR_ALL/GHR_ALL_named_Metadata.csv"))

GHR_acc_list_longseq <- FindLongestSeq(GHR_ALL_Metadata$Accession)

write.csv(GHR_acc_list_longseq, 
          file = file.path(file_location, 
                           "GHR_LONGSEQ_Metadata.csv")
)

GHR_acc_list_longseq <- read.csv(file.path(file_location, 
                                            "GHR_LONGSEQ_Metadata.csv"))

# Accession number list
writeLines(GHR_acc_list_longseq$Accession,
           file.path(file_location, 
                     "GHR_LONGSEQ_AccNum.txt")
)
# GenBank format file
efetch(GHR_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "GHR_LONGSEQ_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(GHR_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "GHR_LONGSEQ_BatchEntrez_NOSEQ.gb")
)
# Download CDSs as a FASTA file
efetch(GHR_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "fasta_cds_na",
       retmode = "text",
       outfile = file.path(file_location, 
                           "GHR_LONGSEQ_BatchEntrez.fasta")
)

# Add taxonomic information
GHR_LONGSEQ <- 
  read.fasta(file.path(file_location, 
                       "GHR_LONGSEQ_BatchEntrez.fasta"))

GHR_LONGSEQ <- process_gbfasta(GHR_LONGSEQ)

GHR_LONGSEQ <- 
  add_taxon_info(file.path(file_location, 
                           "GHR_LONGSEQ_BatchEntrez_NOSEQ.gb"),
                 GHR_LONGSEQ)

# Add a new column "organism_AccNum"
GHR_LONGSEQ$organism_AccNum <- paste(GHR_LONGSEQ$organism,
                                      GHR_LONGSEQ$AccNum, 
                                      sep = "_")

# Write a FASTA file
dat2fasta(GHR_LONGSEQ %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "GHR_LONGSEQ/GHR_LONGSEQ_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
write.csv(GHR_LONGSEQ %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(GHR_LONGSEQ$seq.text)),
          file.path(file_location, 
                    "GHR_LONGSEQ/GHR_LONGSEQ_named_Metadata.csv")
)

##### FASTA to NEXUS #####
write.nexus.data(read.FASTA(file.path(file_location,
                                      "GHR_ALL/GHR_ALL_named_ALGN.fasta")), 
                 file.path(file_location, 
                           "GHR_ALL/GHR_ALL_named_ALGN.nex"),
                 interleaved = F)

##### Dendroscope #####
print(paste0(read.csv(file.path(file_location, 
                                "GHR_LONGSEQ/GHR_LONGSEQ_named_Metadata.csv"))$Accession, 
             collapse = "|"))

##### LONGSEQ FINAL #####
GHR_acc_list_longseq_FINAL <- 
  read.csv(file.path(file_location, 
                     "GHR_LONGSEQ/GHR_LONGSEQ_named_Metadata_checked_FINAL.csv"))

# GenBank format file
efetch(GHR_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "GHR_LONGSEQ_FINAL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(GHR_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "GHR_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb")
)
# Download CDSs as a FASTA file
efetch(GHR_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "fasta_cds_na",
       retmode = "text",
       outfile = file.path(file_location, 
                           "GHR_LONGSEQ_FINAL_BatchEntrez.fasta")
)

# Read in the FASTA file
GHR_LONGSEQ_FINAL <- 
  read.fasta(file.path(file_location, 
                       "GHR_LONGSEQ_FINAL_BatchEntrez.fasta"))

GHR_LONGSEQ_FINAL <- process_gbfasta(GHR_LONGSEQ_FINAL)

# Add taxonomic information
GHR_LONGSEQ_FINAL <- 
  add_taxon_info(file.path(file_location, 
                           "GHR_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb"),
                 GHR_LONGSEQ_FINAL,
                 family = F,
                 subfamily = F,
                 subspecies = F)

# Substitute names
# Chimarrogale himalayica
# Merge two Erinaceus species
GHR_LONGSEQ_FINAL$organism <- gsub("Chimarrogale_leander", 
                                    "Chimarrogale_himalayica", 
                                    GHR_LONGSEQ_FINAL$organism)

GHR_LONGSEQ_FINAL$organism <- gsub("Erinaceus_(concolor|europaeus)", 
                                    "Erinaceus_spp", 
                                    GHR_LONGSEQ_FINAL$organism)

GHR_LONGSEQ_FINAL$organism <- gsub("Scapanus_(latimanus|orarius|townsendii)", 
                                    "Scapanus_spp", 
                                    GHR_LONGSEQ_FINAL$organism)

# Write a FASTA file
dat2fasta(GHR_LONGSEQ_FINAL %>%
            select(organism, seq.text) %>%
            rename(seq.name = organism),
          file.path(file_location, 
                    "GHR_LONGSEQ_FINAL/GHR_LONGSEQ_FINAL_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
# The metadata should be the same as GHR_LONGSEQ/GHR_LONGSEQ_named_Metadata_checked_FINAL.csv
write.csv(GHR_LONGSEQ_FINAL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(GHR_LONGSEQ_FINAL$seq.text)),
          file.path(file_location, 
                    "GHR_LONGSEQ_FINAL/GHR_LONGSEQ_FINAL_named_Metadata.csv")
)
