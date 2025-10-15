file_location_DNA <- "../metadataForDNA"
dir.create(file.path(file_location_DNA, "mitoGenBankHits"))
file_location <- file.path(file_location_DNA, "mitoGenBankHits")

exclude_terms <- "(scaffold OR predicted OR unverified OR whole genome shotgun sequence)"

table(mtDNAterms$Locus) # package "AnnotationBustR"

write.csv(mtDNAterms,
          row.names = F,
          file = file.path(file_location, "mtDNAterms.csv"))

##### perform_mito_search #####
perform_mito_search <- function(locus) {
  esearch <- entrez_search(
    db = "nucleotide",
    term = paste0("(",
                  paste0(subset(mtDNAterms, Locus == locus)$Name, 
                         collapse = " OR "),
                  ") AND (",
                  trimws(searchOrganismNames),
                  ") AND (mitochondrion OR mitochondrial) NOT ",
                  exclude_terms),
    use_history = TRUE
  )
  
  output_file <- paste0(locus, "_summaryTable.csv")
  
  esearch_summary <- get_esearch_summary(esearch$web_history, 
                                         soricidMetadata)
  write.csv(
    esearch_summary,
    file = file.path(file_location, output_file)
  )
  
  return(esearch_summary)
  
}

##### mito_locus_names #####
mito_locus_names <- as.character(unique(subset(mtDNAterms, 
                                               Type %in% c("CDS", "rRNA"))$Locus))

##### Search #####
GenBank_hits_Mito <- data.frame(Locus = character(),
                                Species_Counts = integer(),
                                Sequence_Counts = integer(),
                                stringsAsFactors = FALSE)

for (i in 1:length(mito_locus_names)){
  result <- perform_mito_search(mito_locus_names[i])
  
  # Exclude the last row (Total_count)
  result <- result[1:(nrow(result)-1), ]
  
  # Convert Sequence_Counts to numeric
  result$Sequence_Counts <- as.numeric(result$Sequence_Counts)
  
  new_row <- data.frame(Locus = mito_locus_names[i],
                        Species_Counts = nrow(result),
                        Sequence_Counts = sum(result$Sequence_Counts))
  
  GenBank_hits_Mito <- rbind(GenBank_hits_Mito, new_row)
  
}

print(GenBank_hits_Mito)

write.csv(
  GenBank_hits_Mito,
  file = file.path(file_location, "mitoGenBankHits.csv")
)
