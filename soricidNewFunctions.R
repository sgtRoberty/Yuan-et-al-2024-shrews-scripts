##### process_gbfasta() #####
process_gbfasta <- function(gbfasta){
  gbfasta$gene <- gsub(".*gene=([^]\\[]*).*", "\\1", gbfasta$seq.name)
  gbfasta$gene[gbfasta$gene == gbfasta$seq.name] <- ""
  gbfasta$protein <- gsub(".*protein=([^]\\[]*).*", "\\1", gbfasta$seq.name)
  gbfasta$protein[gbfasta$protein == gbfasta$seq.name] <- ""
  gbfasta$seq.name <- gsub(".*lcl\\|([^.]*)\\..*", "\\1", gbfasta$seq.name)
  return(gbfasta)
}

##### add_taxon_info() #####
get_taxon_info <- function(org_string, 
                           subspecies = TRUE, 
                           family = TRUE, 
                           subfamily = TRUE) {
  if (subspecies) {
    taxa <- gsub("^(.*?) Eukaryota;.*", "\\1", org_string)
  } else {
    taxa <- gsub("^(\\S+\\s+\\S+).*", "\\1", org_string)
  }
  taxa <- gsub("-", "_", taxa)
  
  if (family) {
    family_name <- sub(".*; ([[:alpha:]]+idae)[^;]*;.*", "\\1", org_string)
  } else {
    family_name <- ""
  }
  
  if (subfamily) {
    subfamily_name <- sub(".*; ([[:alpha:]]+inae)?[^;]*;.*", "\\1", org_string)
  } else {
    subfamily_name <- ""
  }
  
  if (family || subfamily) {
    name <- paste(family_name, subfamily_name, taxa, sep = "_")
  } else {
    name <- taxa
  }
  
  name <- gsub(" ", "_", name)
  name
}

add_taxon_info <- function(gb_file, data_frame, 
                           subspecies = TRUE, 
                           family = TRUE, 
                           subfamily = TRUE) {
  gb <- read.gb(gb_file, Type = "nfnr")
  taxon_info_named <- setNames(sapply(gb, function(x) get_taxon_info(x$ORGANISM, subspecies, family, subfamily)), names(gb))
  match_indices <- match(data_frame$seq.name, names(taxon_info_named))
  data_frame$organism[!is.na(match_indices)] <- taxon_info_named[match_indices[!is.na(match_indices)]]
  return(data_frame)
}

##### get_esearch_summary #####
get_esearch_summary <- function(web_history, metadata_df) {
  eSummary <- 
    lapply(entrez_summary(db = "nucleotide", 
                          web_history = web_history,
                          retmode = "xml"), 
           function(sublist) {
             list(
               title = sublist[["Title"]]
             )
           })
  
  eDataFrame <- bind_rows(map(eSummary, ~ bind_rows(map(list(.x), flatten))))
  
  eDataFrame$first_two_words <- str_extract(eDataFrame$title, "^\\w+\\W+\\w+")
  
  genus_patterns <- paste0("(?i)\\b", unique(metadata_df$Genus), "\\s+\\p{L}+")
  eDataFrame$species_name <- apply(sapply(genus_patterns, 
                                          function(p) str_extract(eDataFrame$title, p)
  ), 
  1, function(x) paste(na.omit(x), collapse = "")
  )
  
  # If species_name is empty, first_two_words of the titles will be used
  eDataFrame$species_name[eDataFrame$species_name == ""] <- eDataFrame$first_two_words[eDataFrame$species_name == ""]
  
  summaryTable <- data.frame(table(eDataFrame$species_name))
  
  # Convert factor column to character
  summaryTable$Var1 <- as.character(summaryTable$Var1)
  
  # Add a row for "Total_count" with the sum of total numbers
  total_count <- sum(summaryTable$Freq)
  summaryTable <- rbind(summaryTable, c("Total_count", total_count))
  
  # Rename the column names
  names(summaryTable) <- c("Species_Names", "Sequence_Counts")
  
  return(summaryTable)
}

