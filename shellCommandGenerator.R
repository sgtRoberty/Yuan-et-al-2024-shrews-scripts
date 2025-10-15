file_location <- "../R_code/ShellCommands"

# mito_locus_names_ShellCommands
# Locus names "COI", "COII" and "COIII" replaced by "COX1", "COX2" and "COX3"
mito_locus_names_ShellCommands <- 
  gsub("COI", "COX1", 
       gsub("COII", "COX2", 
            gsub("COIII", "COX3", 
                 as.character(unique(subset(mtDNAterms, 
                                            Type %in% c("CDS", "rRNA"))$Locus)))))

# mito_locus_type_ShellCommands - A dataframe containing locus names and types (rRNA or CDS)
# Locus names "COI", "COII" and "COIII" replaced by "COX1", "COX2" and "COX3"
mito_locus_type_ShellCommands <- 
  unique(subset(mtDNAterms, 
                Type %in% c("CDS", "rRNA"))[, 1:2])

mito_locus_type_ShellCommands$Locus <- 
  gsub("COI", "COX1", 
       gsub("COII", "COX2", 
            gsub("COIII", "COX3", 
                 mito_locus_type_ShellCommands$Locus)))

# nuclear_locus_names
nuclearGeneTerms <- read.csv("../metadataForDNA/nucGenBankHits/nucGeneTerms.csv")
nuclear_locus_names <- as.character(unique(subset(nuclearGeneTerms, 
                                                  Type %in% c("CDS"))$Locus))

##### extract_genes.pl commands #####

# Open the file for writing
sink(file.path(file_location, "extract_genes_pl_Commands.txt"), 
     append = FALSE)

for (i in 1:length(mito_locus_type_ShellCommands[[1]])) {
  if (mito_locus_type_ShellCommands$Type[i] == "CDS") {
    
    cat(paste0("extract_genes.pl -g ", 
               mito_locus_names_ShellCommands[i], "_ALL_BatchEntrez.gb -out ",
               mito_locus_names_ShellCommands[i], "_ALL -regiontypes CDS -k"), "\n")
    
    cat(paste0("extract_genes.pl -g ", 
               mito_locus_names_ShellCommands[i], "_LONGSEQ_BatchEntrez.gb -out ",
               mito_locus_names_ShellCommands[i], "_LONGSEQ -regiontypes CDS -k"), "\n")
    
    cat(paste0("extract_genes.pl -g ", 
               mito_locus_names_ShellCommands[i], "_LONGSEQ_FINAL_BatchEntrez.gb -out ",
               mito_locus_names_ShellCommands[i], "_LONGSEQ_FINAL -regiontypes CDS -k"), "\n")
    
    cat("\n")
    
  } else if (mito_locus_type_ShellCommands$Type[i] == "rRNA") {
    
    cat(paste0("extract_genes.pl -g ", 
               mito_locus_names_ShellCommands[i], "_ALL_BatchEntrez.gb -out ",
               mito_locus_names_ShellCommands[i], "_ALL -regiontypes rRNA -k"), "\n")
    
    cat(paste0("extract_genes.pl -g ", 
               mito_locus_names_ShellCommands[i], "_LONGSEQ_BatchEntrez.gb -out ",
               mito_locus_names_ShellCommands[i], "_LONGSEQ -regiontypes rRNA -k", "\n"))
    
    cat(paste0("extract_genes.pl -g ", 
               mito_locus_names_ShellCommands[i], "_LONGSEQ_FINAL_BatchEntrez.gb -out ",
               mito_locus_names_ShellCommands[i], "_LONGSEQ_FINAL -regiontypes rRNA -k"), "\n")
    
    cat("\n")
    
  }
}

# Close the file
sink()

##### Clustal Omega #####

all_locus_names <- c(mito_locus_names_ShellCommands, nuclear_locus_names)

# Open the file for writing
sink(file.path(file_location, "clustalo_Commands.txt"), 
     append = FALSE)

for (i in 1:length(all_locus_names)) {
  
  cat(paste0("clustalo --infile=", all_locus_names[i], "_ALL_named.fasta --outfile=", 
               all_locus_names[i], "_ALL_named_ALGN.fasta --threads=4 -v"), "\n")
  
  cat(paste0("clustalo --infile=", all_locus_names[i], "_LONGSEQ_FINAL_named.fasta --outfile=", 
               all_locus_names[i], "_LONGSEQ_FINAL_named_ALGN.fasta --threads=4 -v"), "\n")
  
  cat("\n")
  
}

# Close the file
sink()

# Open the file for writing
sink(file.path(file_location, "clustalo_Nesophontes.txt"), 
     append = FALSE)

for (i in 1:length(all_locus_names)) {
  
  cat(paste0("clustalo --p1=LivingTaxa_Unwrapped_EDITING/", all_locus_names[i], "_LONGSEQ_FINAL_named_ALGN_unwrap.fasta --p2=Brace2016Nesophontes/Nesophontes_", 
             all_locus_names[i], ".fasta --out=AllTaxa_ALGN/", all_locus_names[i],"_LONGSEQ_FINAL_Nesoph_ALGN.fasta --threads=4 -v"), "\n")
  
  cat("\n")
  
}

# Open the file for writing
sink(file.path(file_location, "clustalo_recentTaxa.txt"), 
     append = FALSE)

for (i in 1:length(all_locus_names)) {
  
  cat(paste0("clustalo --in=recentTaxa_", all_locus_names[i], ".fasta --out=recentTaxa_", 
             all_locus_names[i], "_ALGN.fasta --threads=8 -v"), "\n")
  
  cat("\n")
  
}

# Close the file
sink()

##### PAUP* NJ #####
dir.create("../R_code/ShellCommands/paup_nj_Commands")
paupNJ_file_location <- "../R_code/ShellCommands/paup_nj_Commands"
# Iterate through all_locus_names
for (name in all_locus_names) {
  # Generate the file name
  file_name <- file.path(paupNJ_file_location, 
                         paste0(name, "_ALL_paup_nj.txt"))
  
  # Open the file for writing
  cat("#NEXUS\n\nBEGIN PAUP;\n\n\texecute ", 
      name, "_ALL_named_ALGN.nex;\n\tnj;\n\tsavetrees brlens=yes file=",
      name, "_ALL_named_ALGN_NJ.tre;\n\nEND;", file = file_name, sep = "")
  
}