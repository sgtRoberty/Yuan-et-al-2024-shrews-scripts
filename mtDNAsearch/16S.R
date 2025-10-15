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

file_location <- "../GenBankSeqs/rRNA_16S"

dir.create(file.path(file_location))
dir.create(file.path(file_location, "rRNA_16S_ALL"))
dir.create(file.path(file_location, "rRNA_16S_LONGSEQ"))
dir.create(file.path(file_location, "rRNA_16S_LONGSEQ_FINAL"))


exclude_terms <- "(scaffold OR predicted OR unverified OR whole genome shotgun sequence)"

# Read in all the living taxon names for GenBank Search
# Generate search term "searchOrganismNames" for GenBank search
soricidLivingTaxa <- read.csv(file.path(file_location_DNA, 
                                        "soricidLivingTaxa_GenBankSearch.csv"))[[1]]

searchOrganismNames <- paste0(soricidLivingTaxa, "[organism]") %>%
  paste(collapse = " OR ") %>%
  trimws()

##### rRNA_16S #####
rRNA_16S_esearch <- esearch(
  db = "nucleotide",
  term = paste0("(",
                paste0(subset(mtDNAterms, Locus == "rRNA_16S")$Name, 
                       collapse = " OR "), 
                ") AND (",
                trimws(searchOrganismNames),
                ") AND (mitochondrion OR mitochondrial) NOT ",
                exclude_terms),
  retmax = 6000,
  usehistory = T
)

rRNA_16S_esearch

##### ALL sequences #####
# Accession number list
efetch(rRNA_16S_esearch,
       db = "nuccore",
       rettype = "acc",
       retmode = "text",
       outfile = file.path(file_location, 
                           "rRNA_16S_ALL_AccNum.txt")
)
# GenBank format file
efetch(rRNA_16S_esearch,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "rRNA_16S_ALL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(rRNA_16S_esearch,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "rRNA_16S_ALL_BatchEntrez_NOSEQ.gb")
)

# Read in the accession number list
rRNA_16S_acc_list <- read.table(file.path(file_location, 
                                          "rRNA_16S_ALL_AccNum.txt"))
rRNA_16S_acc_list <- as.character(rRNA_16S_acc_list[,1])

##### LONGest SEQuences #####
# Find the longest sequence for each species
rRNA_16S_acc_list_longseq <- FindLongestSeq(rRNA_16S_acc_list) 
# Longest sequence metadata
write.csv(rRNA_16S_acc_list_longseq, 
          file = file.path(file_location, 
                           "rRNA_16S_LONGSEQ_Metadata.csv")
)

rRNA_16S_acc_list_longseq <- read.csv(file.path(file_location, 
                                                "rRNA_16S_LONGSEQ_Metadata.csv"))
# Longest sequence accession number list
writeLines(rRNA_16S_acc_list_longseq$Accession,
           file.path(file_location, 
                     "rRNA_16S_LONGSEQ_AccNum.txt")
)
# GenBank format file
efetch(rRNA_16S_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "rRNA_16S_LONGSEQ_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(rRNA_16S_acc_list_longseq$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "rRNA_16S_LONGSEQ_BatchEntrez_NOSEQ.gb")
)

##### \biotools\extract_genes.pl used to extract 16S rRNAs. Read README_ALL.txt and README_LONGSEQ.txt for further notes. #####

##### ALL #####
rRNA_16S_ALL <- 
  read.fasta(file.path(file_location, 
                       "rRNA_16S_ALL/LSU.fa"))

rRNA_16S_ALL <- 
  add_taxon_info(file.path(file_location, 
                           "rRNA_16S_ALL_BatchEntrez_NOSEQ.gb"),
                 rRNA_16S_ALL)

rRNA_16S_ALL$organism_AccNum <- paste(rRNA_16S_ALL$organism,
                                      rRNA_16S_ALL$seq.name, 
                                      sep = "_")

dat2fasta(rRNA_16S_ALL %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "rRNA_16S_ALL/rRNA_16S_ALL_named.fasta")
)

write.csv(rRNA_16S_ALL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(rRNA_16S_ALL$seq.text)),
          file.path(file_location, 
                    "rRNA_16S_ALL/rRNA_16S_ALL_named_Metadata.csv")
)

##### LONGSEQ #####
rRNA_16S_LONGSEQ <- 
  read.fasta(file.path(file_location, 
                       "rRNA_16S_LONGSEQ/LSU.fa"))

rRNA_16S_LONGSEQ <- 
  add_taxon_info(file.path(file_location, 
                           "rRNA_16S_LONGSEQ_BatchEntrez_NOSEQ.gb"),
                 rRNA_16S_LONGSEQ)

rRNA_16S_LONGSEQ$organism_AccNum <- paste(rRNA_16S_LONGSEQ$organism,
                                          rRNA_16S_LONGSEQ$seq.name, 
                                          sep = "_")

dat2fasta(rRNA_16S_LONGSEQ %>%
            select(organism_AccNum, seq.text) %>%
            rename(seq.name = organism_AccNum),
          file.path(file_location, 
                    "rRNA_16S_LONGSEQ/rRNA_16S_LONGSEQ_named.fasta")
)

write.csv(rRNA_16S_LONGSEQ %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(rRNA_16S_LONGSEQ$seq.text)),
          file.path(file_location, 
                    "rRNA_16S_LONGSEQ/rRNA_16S_LONGSEQ_named_Metadata.csv")
)

##### FASTA to NEXUS #####
write.nexus.data(read.FASTA(file.path(file_location, 
                                      "rRNA_16S_ALL/rRNA_16S_ALL_named_ALGN.fasta")), 
                 file.path(file_location, 
                           "rRNA_16S_ALL/rRNA_16S_ALL_named_ALGN.nex"),
                 interleaved = F)

##### Dendroscope #####
print(paste0(read.csv(file.path(file_location, 
                                "rRNA_16S_LONGSEQ/rRNA_16S_LONGSEQ_named_Metadata.csv"))$Accession, 
             collapse = "|"))

##### LONGSEQ FINAL #####
rRNA_16S_acc_list_longseq_FINAL <- 
  read.csv(file.path(file_location, 
                     "rRNA_16S_LONGSEQ/rRNA_16S_LONGSEQ_named_Metadata_checked_FINAL.csv"))

# GenBank format file
efetch(rRNA_16S_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       outfile = file.path(file_location, 
                           "rRNA_16S_LONGSEQ_FINAL_BatchEntrez.gb")
)
# GenBank format file WITHOUT sequences
efetch(rRNA_16S_acc_list_longseq_FINAL$Accession,
       db = "nuccore",
       rettype = "gb",
       retmode = "text",
       seqstop = 1,
       outfile = file.path(file_location, 
                           "rRNA_16S_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb")
)

# Read in the FASTA file
rRNA_16S_LONGSEQ_FINAL <- 
  read.fasta(file.path(file_location, 
                       "rRNA_16S_LONGSEQ_FINAL/LSU.fa"))

# Add taxonomic information
rRNA_16S_LONGSEQ_FINAL <- 
  add_taxon_info(file.path(file_location, 
                           "rRNA_16S_LONGSEQ_FINAL_BatchEntrez_NOSEQ.gb"),
                 rRNA_16S_LONGSEQ_FINAL,
                 family = F,
                 subfamily = F,
                 subspecies = F)

# Substitute names
# Chimarrogale himalayica
# Merge two Erinaceus species
rRNA_16S_LONGSEQ_FINAL$organism <- gsub("Chimarrogale_leander", 
                                        "Chimarrogale_himalayica", 
                                        rRNA_16S_LONGSEQ_FINAL$organism)

rRNA_16S_LONGSEQ_FINAL$organism <- gsub("Erinaceus_(concolor|europaeus)", 
                                        "Erinaceus_spp", 
                                        rRNA_16S_LONGSEQ_FINAL$organism)

rRNA_16S_LONGSEQ_FINAL$organism <- gsub("Scapanus_(latimanus|orarius|townsendii)", 
                                        "Scapanus_spp", 
                                        rRNA_16S_LONGSEQ_FINAL$organism)

# Write a FASTA file
dat2fasta(rRNA_16S_LONGSEQ_FINAL %>%
            select(organism, seq.text) %>%
            rename(seq.name = organism),
          file.path(file_location, 
                    "rRNA_16S_LONGSEQ_FINAL/rRNA_16S_LONGSEQ_FINAL_named.fasta")
)

# Write a csv file to record metadata (accession numbers and species names)
# The metadata should be the same as rRNA_16S_LONGSEQ/rRNA_16S_LONGSEQ_named_Metadata_checked_FINAL.csv

write.csv(rRNA_16S_LONGSEQ_FINAL %>%
            select(organism, seq.name) %>%
            rename(Species = organism, Accession = seq.name) %>%
            mutate(Length = nchar(rRNA_16S_LONGSEQ_FINAL$seq.text)),
          file.path(file_location, 
                    "rRNA_16S_LONGSEQ_FINAL/rRNA_16S_LONGSEQ_FINAL_named_Metadata.csv")
)
