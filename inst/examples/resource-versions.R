# Rscript --vanilla resource-versions.R
# Self-contained demonstration with two artificial markers and no network.
library(gact)
root <- tempfile()
v <- "hsa.GRCh38.0.0.1"
ga <- createDB(v,root)
ga$rsids <- c("rs1","rs2")
for(f in c("markers.txt.gz","cpra.txt.gz"))
  writeLines("axis",file.path(ga$dirs[["marker"]],f))
sets <- ga$dirs[["gsets"]]
saveRDS(list(g1="rs1",g2="rs2"),file.path(sets,"ensg2rsids.rds"))
saveRDS(list(old="g1"),file.path(sets,"reactome2ensg.rds"))
saveRDS(ga,file.path(ga$dbdir,paste0("GAlist_",v,".rds")))
reopen <- function() gact(task="open",dbdir=root,version=v)
ga <- reopen()
print(inventoryDB(ga,counts=FALSE)$versions)

files <- file.path(root,c("Ensembl2Reactome.txt","ReactomePathways.txt"))
writeLines("g2\tR-HSA-2",files[1])
writeLines("R-HSA-2\tExample",files[2])
# In real use obtain expected digests independently from the provider.
hashes <- vapply(files,function(f) digest::digest(file=f,algo="sha256"),"")
ga <- downloadDB(ga,"reactome",release="demo",resources=files,sha256=hashes)
ga <- gact(ga,task="select",resource="Reactome",release="demo",
           source=file.path(ga$dirs[["reactome"]],"demo"))
stopifnot(identical(getMarkerSets(reopen(),"Pathways")[[1]],"rs2"))
score <- file.path(root,"score.tsv")
writeLines(c("id\tfeature\tvalue","rs1\tscore\t2"),score)
invisible(ingestAnnotation(ga,score,"Demo","variant","rsid","quantitative",version="one"))
ga <- gact(ga,task="select",resource="annotation/Demo",release="one")
print(subset(inventoryDB(ga,counts=FALSE)$versions,selected))
pin <- gact(ga,task="pin",release="example")
ga <- gact(ga,task="select",resource="Reactome",release="legacy")
original <- gact(task="open",GAlist=pin)
stopifnot(identical(getFeatureSets(original,"Pathways")[[1]],"g2"),
          identical(getFeatureSets(reopen(),"Pathways")[[1]],"g1"))
print(inventoryDB(reopen(),counts=FALSE)$versions)

# For an installed GWAS collection and a verified local recipe.
add_study <- function(ga,accession,recipes) {
  ingestGWAS(ga,selection=accession,recipe_dir=recipes,storage="z")
}

# For a registered GWAS specification with studies, model and output defined.
plan_original <- function(spec,pin,expected_sha256) {
  spec$resources$database <- pin
  spec$resources$identity <- expected_sha256
  gminer::gminer(spec=spec,action="plan")
}
