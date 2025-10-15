library(ape)
soricid <- read.nexus("../data/faurby-svenning2015_Soricidae.nex")
soricid_treenames <- c()
for (num in 1:length(soricid)){
  soricid_treenames <- append(soricid_treenames, 
                              paste("tree_", num, sep = ""))
}
names(soricid) <- soricid_treenames

write.nexus.tree(soricid, 
            file = "../data/faurby-svenning2015_Soricidae_renamedtrees.nex",
            translate = F)
remove(soricid, soricid_treenames)
