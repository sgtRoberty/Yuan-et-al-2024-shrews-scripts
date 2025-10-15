rm(list = ls())

library(phangorn)
library(Claddis)

morph <- read.phyDat(file.choose(), 
                     format = "nexus", 
                     type = "STANDARD")

morph <- read_nexus_matrix(file.choose())

example_matrix <- paste("#NEXUS", "", "BEGIN DATA;",
                        "\tDIMENSIONS  NTAX=5 NCHAR=5;",
                        "\tFORMAT SYMBOLS= \" 0 1 2\" MISSING=? GAP=- ;",
                        "MATRIX", "", "Taxon_1  010?0", "Taxon_2  021?0",
                        "Taxon_3  02(012)11", "Taxon_4  01{12}-1",
                        "Taxon_5  001-1", ";", "END;", "",
                        "BEGIN ASSUMPTIONS;",
                        "\tOPTIONS  DEFTYPE=unord PolyTcount=MINSTEPS ;",
                        "\tTYPESET * UNTITLED  = unord: 1 3-5, ord: 2;",
                        "\tWTSET * UNTITLED  = 1: 2, 2: 1 3-5;",
                        "END;", sep = "\n")

cat(example_matrix, file = "morphmatrix.nex")

file.remove("morphmatrix.nex")

morph.matrix <- read_nexus_matrix("soricidMorph208Matrix.nex")

for (taxon in (1:length(morph.matrix[["matrix_1"]][["matrix"]][,1]))){
  
  cat(names(morph.matrix[["matrix_1"]][["matrix"]][,1])[taxon])
  na_count <- sum(is.na(morph.matrix[["matrix_1"]][["matrix"]][taxon,]))
  
  portion <- morph.matrix[["matrix_1"]][["matrix"]][taxon,]
  portion[is.na(portion)] <- "NA_placeholder"
  empty_count <- sum(portion == "")
  
  poly_count <- length(grep("&|/", morph.matrix[["matrix_1"]][["matrix"]][taxon,]))
  cat("\n")
  cat("Number of NA (Missing):", na_count, "\n")
  cat("Proportion of NA (Missing):", na_count/208, "\n")
  cat("Number of empty (gaps):", empty_count, "\n")
  cat("Proportion of empty (gaps):", empty_count/208, "\n")
  cat("Number of '&' or '/' (polymorphism):", poly_count, "\n")
  cat("Proportion of polymorphism:", poly_count/208, "\n")
  cat("\n")
  
  write(paste(
    names(morph.matrix[["matrix_1"]][["matrix"]][,1])[taxon],
    na_count,
    na_count/208,
    empty_count,
    empty_count/208,
    poly_count,
    poly_count/208,
    sep = ","),
    file.path("soricidMorph208Matrix.csv"), 
    append = T)
  
}

