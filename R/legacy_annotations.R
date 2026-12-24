#' @export
#'
#' @title Build legacy GACT annotation sets
#'
#' @description Reads local annotation resources and writes legacy gene, interaction, drug and marker mappings.
#'
#' @param GAlist GACT database list containing directory paths, study metadata and mappings.
#' @param what Character vector enabling the additional regulatory, diseases or atc branches. Core Ensembl, gene and interaction preparation runs regardless of this value.
#' @param upstream,downstream Gene-boundary extensions in kilobases for marker mapping.
#' @param min_combined_score Minimum STRING/STITCH combined interaction score.
#' @param min_interactions Minimum interaction-set size used by the legacy preparation.
#'
#' @details This is the legacy monolithic builder, with hard-coded resource filenames and build assumptions. Use createSetsDB() for current preparation. Existing output files can be overwritten; resources must already be available locally.
#'
#' @return Updated GAlist, with mapping and set RDS files written to its database directories.
#' @export
createSetsDB0 <- function(GAlist = NULL, what="ensembl",
                         upstream=35, downstream=10,
                         min_combined_score=900, min_interactions=5) {

 # default sets (order of execution is important)

 GAlist$map <- vector(mode = "list", length = length(GAlist$mapfiles))
 for(i in 1:length(GAlist$mapfiles)) {
  #GAlist$map[[i]] <- readRDS(file.path(GAlist$dirs["gsets"],GAlist$mapfiles[i]))
  GAlist$map[[i]] <- readRDS(GAlist$mapfiles[i])
 }
 names(GAlist$map) <- names(GAlist$mapfiles)
 GAlist$map <- GAlist$map[c("eg2ensg", "ensg2eg", "ensg2sym", "ensp2ensg")]


 # Ensembl genes, proteins, transcripts
 #file <- file.path(GAlist$dirs["gsets"],"GRCh38.109.entrez.tsv.gz")
 file <- file.path(GAlist$dirs["ensembl"],"GRCh38.109.entrez.tsv.gz")
 ensembl <- fread(file, data.table=FALSE)
 ensembl <- ensembl[!ensembl$protein_stable_id=="-",]

 # The legacy route retains the source casing of cross-reference IDs.
 mappings <- .gact_ensembl_maps(ensembl)
 for (name in names(mappings)) {
  GAlist$map[[name]] <- mappings[[name]]
  saveRDS(mappings[[name]], file.path(GAlist$dirs["gsets"], paste0(name, ".rds")))
 }

 # Gene marker sets
 # Specify parameters
 #upstream <- 35
 #downstream <- 10

 markers <- fread(file.path(GAlist$dirs["marker"],"markers.txt.gz"),
                  data.table=FALSE)


 upstream <- upstream*1000
 downstream <- downstream*1000

 #filesGRC <-  c(file.path(GAlist$dirs["gsets"],"Homo_sapiens.GRCh37.87.gtf.gz"),
 #               file.path(GAlist$dirs["gsets"],"Homo_sapiens.GRCh38.109.gtf.gz"))
 filesGRC <-  c(file.path(GAlist$dirs["ensembl"],"Homo_sapiens.GRCh37.87.gtf.gz"),
                file.path(GAlist$dirs["ensembl"],"Homo_sapiens.GRCh38.109.gtf.gz"))
 setsfilesGRC <-  c(file.path(GAlist$dirs["gsets"],"GRCh37.ensg2rsids.rds"),
                    file.path(GAlist$dirs["gsets"],"GRCh38.ensg2rsids.rds"))

 for (j in seq_along(filesGRC)) {
  df <- fread(filesGRC[j], data.table=FALSE,skip=1, header=FALSE)
  colnames(df) <- c("chr","source","type","start","end","score","strand","phase","attributes")
  df <- df[df$type=="gene" & df$source=="ensembl_havana",]
  att <- strsplit(df$attributes, ";")
  att <- lapply(att, function(x){gsub("\"","",x)})
  gene_id <- sapply(att, function(x){ x[grep("gene_id",x)]})
  df$gene_id <- gsub("gene_id ","",gene_id)
  df <- df[,c("gene_id","chr","source", "type", "start", "end","strand")]
  df <- df[!df$chr=="X",]
  df <- df[!df$chr=="Y",]
  df <- df[as.character(df$chr)%in%as.character(1:22),]
  df$chr <- as.integer(df$chr)

  ensg2rsids <- vector("list", nrow(df))
  ensg2cpra <- vector("list", nrow(df))

  start <- df$start-upstream
  start[start<1] <- 1
  end <- df$end+downstream
  maxpos <- max(markers$pos,end)
  pos <- 1:maxpos
  ensg2rsids <- vector("list", nrow(df))
  for (chr in 1:22) {
   message(paste("Processing chr:",chr))
   rsids <- rep(NA, maxpos)
   rsids[as.integer(markers[markers$chr==chr,"pos"])] <- markers[markers$chr==chr,"rsids"]
   for (i in 1:nrow(df)) {
    if(df$chr[i]==chr) {
     grsids <- rsids[start[i]:end[i]]
     ensg2rsids[[i]] <- grsids[!is.na(grsids)]
    }
   }
  }
  names(ensg2rsids) <- df$gene_id
  empty <- sapply(ensg2rsids, function(x){ identical(x, character(0))})
  ensg2rsids <- ensg2rsids[!empty]
  saveRDS(ensg2rsids, file = setsfilesGRC[j])
 }

 ensg2rsids <- readRDS(file = file.path(GAlist$dirs["gsets"], "ensg2rsids.rds"))
 sets <- mapSetsDB(sets=ensg2rsids, featureID=markers$rsids, index=TRUE)
 chr <- sapply(sets, function(x) {unique(markers$chr[x])})
 start <- sapply(sets, function(x) {min(markers$pos[x])})
 stop <- sapply(sets, function(x) {max(markers$pos[x])})
 df <- data.frame(EnsemblID=names(sets),chr=chr,start=start,stop=stop)
 df$length <- df$stop-df$start
 saveRDS(df, file = file.path(GAlist$dirs["gsets"], "genesplus_annotation.rds"))

 ensg2rsids <- readRDS(file = file.path(GAlist$dirs["gsets"], "GRCh37.ensg2rsids.rds"))
 sets <- mapSetsDB(sets=ensg2rsids, featureID=markers$rsids, index=TRUE)
 chr <- sapply(sets, function(x) {unique(markers$chr[x])})
 start <- sapply(sets, function(x) {min(markers$pos[x])})
 stop <- sapply(sets, function(x) {max(markers$pos[x])})
 df <- data.frame(EnsemblID=names(sets),chr=chr,start=start,stop=stop)
 df$length <- df$stop-df$start
 saveRDS(df, file = file.path(GAlist$dirs["gsets"], "GRCh37_genesplus_annotation.rds"))

 ensg2rsids <- readRDS(file = file.path(GAlist$dirs["gsets"], "GRCh38.ensg2rsids.rds"))
 sets <- mapSetsDB(sets=ensg2rsids, featureID=markers$rsids, index=TRUE)
 chr <- sapply(sets, function(x) {unique(markers$chr[x])})
 start <- sapply(sets, function(x) {min(markers$pos[x])})
 stop <- sapply(sets, function(x) {max(markers$pos[x])})
 df <- data.frame(EnsemblID=names(sets),chr=chr,start=start,stop=stop)
 df$length <- df$stop-df$start
 saveRDS(df, file = file.path(GAlist$dirs["gsets"], "GRCh38_genesplus_annotation.rds"))


 # GWAS catalog
 #dbdir <- file.path(GAlist$dbdir, "gwas")
 dbdir <- file.path(GAlist$dbdir, "gwascatalog")
 gwasfile <- file.path(dbdir, "gwas-catalog-associations_ontology-annotated.tsv")
 gwas <- fread(gwasfile, data.table=FALSE, quote="")
 sets <- split(gwas$SNPS,f=gwas$MAPPED_TRAIT)
 saveRDS(sets, file = file.path(GAlist$dirs["gsets"], "gwas2rsids.rds"))


 # Pubmed to genes
 file <- file.path(GAlist$dirs["gsets"],"gene2pubmed.gz")
 pubmed <- fread(file, data.table = FALSE)
 pubmed <- pubmed[pubmed[,1]%in%9606,-1]
 eg2pmid <- split(pubmed$PubMed_ID,f=as.factor(pubmed$GeneID))
 pmid2eg <- split(pubmed$GeneID,f=as.factor(pubmed$PubMed_ID))
 saveRDS(eg2pmid,file=file.path(GAlist$dirs["gsets"],"eg2pmid.rds"))
 saveRDS(pmid2eg,file=file.path(GAlist$dirs["gsets"],"pmid2eg.rds"))

 #String
 file <- file.path(GAlist$dirs["string"],"9606.protein.links.v12.0.txt.gz")
 #file <- file.path(GAlist$dirs["gsets"],"9606.protein.links.v12.0.txt.gz")
 string <- fread(file, data.table=FALSE)
 string$protein1 <- gsub("9606.","",string$protein1)
 string$protein2 <- gsub("9606.","",string$protein2)
 string  <- string[string$combined_score>=min_combined_score,]
 string <- string[string$protein2%in%names(GAlist$map$ensp2ensg),]
 string <- split( string$protein2,f=as.factor(string$protein1))
 sets <- string[sapply(string ,length)>=min_interactions]
 sets <- lapply(sets,function(x){na.omit(unlist(GAlist$map$ensp2ensg[x]))})
 saveRDS(sets,file=file.path(GAlist$dirs["gsets"],"string2ensg.rds"))

 #Stitch
 file <- file.path(GAlist$dirs["stitch"],"9606.protein_chemical.links.v5.0.tsv.gz")
 #file <- file.path(GAlist$dirs["gsets"],"9606.protein_chemical.links.v5.0.tsv.gz")
 stitch <- fread(file, data.table=FALSE)
 stitch$protein <- gsub("9606.","",stitch$protein)
 stitch <- stitch[stitch$protein%in%names(GAlist$map$ensp2ensg),]
 stitch  <- stitch[stitch$combined_score>=min_combined_score,]
 stitch <- split( stitch$protein,f=as.factor(stitch$chemical))
 sets  <- stitch[sapply(stitch ,length)>=min_interactions]
 sets <- lapply(sets,function(x){na.omit(unlist(GAlist$map$ensp2ensg[x]))})
 saveRDS(sets,file=file.path(GAlist$dirs["gsets"],"stitch2ensg.rds"))

 # Reactome
 file <- file.path(GAlist$dirs["reactome"],"Ensembl2Reactome.txt")
 #file <- file.path(GAlist$dirs["gsets"],"Ensembl2Reactome.txt")
 if(file.exists(file)) {
  reactome <- fread(file, data.table=FALSE, header=FALSE)
  isHSA <- grep("R-HSA",reactome[,2])
  reactome <- reactome[isHSA,]
  reac2ensg <- split(reactome[,1],f=reactome[,2])
  ensg2reac <- split(reactome[,2],f=reactome[,1])
  GAlist$map$reac2ensg <- reac2ensg
  GAlist$map$ensg2reac <- ensg2reac
  saveRDS(reac2ensg,file=file.path(GAlist$dirs["gsets"],"reactome2ensg.rds"))
  saveRDS(ensg2reac,file=file.path(GAlist$dirs["gsets"],"ensg2reactome.rds"))
 }
 file  <- file.path(GAlist$dirs["reactome"],"ReactomePathways.txt")
 #file  <- file.path(GAlist$dirs["gsets"],"ReactomePathways.txt")
 if(file.exists(file)) {
  pathway <- fread(file, data.table=FALSE, header=FALSE)
  isHSA <- grep("R-HSA",pathway[,1])
  pathway <- pathway[isHSA,]
  reac2names <- pathway[,2]
  names(reac2names) <- pathway[,1]
  GAlist$map$reac2names <- reac2names
  saveRDS(reac2names,file=file.path(GAlist$dirs["gsets"],"reactome2names.rds"))
 }

 # Regulatory elements
 if("regulatory"%in%what) {

  build <- "GRCh37"
  #if(build=="GRCh37") file <- file.path(GAlist$dirs["gsets"],"GRCh37.Regulatory_Build.regulatory_features.gff.gz")
  #if(build=="GRCh38") file <- file.path(GAlist$dirs["gsets"],"GRCh38.Regulatory_Build.regulatory_features.gff.gz")
  if(build=="GRCh37") file <- file.path(GAlist$dirs["ensembl"],"GRCh37.Regulatory_Build.regulatory_features.gff.gz")
  if(build=="GRCh38") file <- file.path(GAlist$dirs["ensembl"],"GRCh38.Regulatory_Build.regulatory_features.gff.gz")
  df <- fread(file, data.table=FALSE)
  colnames(df) <- c("chr","source","type","start","end","score","strand","phase","attributes")
  df <- df[df$chr%in%as.character(1:22),]
  df$chr <- as.integer(df$chr)
  df <- df[!is.na(df$chr),]
  att <- strsplit(df$attributes, ";")
  att <- lapply(att, function(x){gsub("\"","",x)})
  att <- sapply(att, function(x){ x[grep("ID=",x)]})
  att <- strsplit(att, ":")
  df$reg_id <- sapply(att, function(x){x[2]})
  rownames(df) <- df$reg_id
  saveRDS(df[,c("reg_id", "type", "chr", "start", "end")],
          file = file.path(GAlist$dirs["gsets"],"regulatory_annotation.rds"))
  #file = file.path(GAlist$dirs["gsets"], paste0(build,"_regulatory_annotation.rds")))

  reg2ensr <- split(df$reg_id, f=as.factor(df$type))
  saveRDS(reg2ensr, file = file.path(GAlist$dirs["gsets"], "reg2ensr.rds"))
  #saveRDS(reg2ensr, file = file.path(GAlist$dirs["gsets"], paste0(build,"_reg2ensr.rds")))

  #markers <- fread(GAlist$markerfiles, data.table=FALSE)
  # this is currently build GRC37
  markers <- fread(file.path(GAlist$dirs["marker"],"markers.txt.gz"),
                   data.table=FALSE)
  start <- df$start
  start[start<1] <- 1
  end <- df$end
  maxpos <- max(markers$pos,end)
  pos <- 1:maxpos
  ensr2rsids <- vector("list", nrow(df))
  for (chr in 1:22) {
   message(paste("Processing chr:",chr))
   rsids <- rep(NA, maxpos)
   rsids[as.integer(markers[markers$chr==chr,"pos"])] <- markers[markers$chr==chr,"rsids"]
   for (i in 1:nrow(df)) {
    if(df$chr[i]==chr) {
     grsids <- rsids[start[i]:end[i]]
     ensr2rsids[[i]] <- grsids[!is.na(grsids)]
    }
   }
  }
  names(ensr2rsids) <- df$reg_id
  empty <- sapply(ensr2rsids, function(x){ identical(x, character(0))})
  ensr2rsids <- ensr2rsids[!empty]
  saveRDS(ensr2rsids, file = file.path(GAlist$dirs["gsets"], "ensr2rsids.rds"))

  reg2rsids <- sapply(reg2ensr, function(x){unique(unlist(ensr2rsids[x]))})
  saveRDS(reg2rsids, file = file.path(GAlist$dirs["gsets"], "reg2rsids.rds"))

  ensg2rsids <- readRDS(file.path(GAlist$dirs["gsets"], "ensg2rsids.rds"))
  ensr2rsids <- readRDS(file.path(GAlist$dirs["gsets"], "ensr2rsids.rds"))

  # Create a data frame from ensr2rsids
  nsets <- sapply(ensr2rsids, length)
  ensr <- rep(names(ensr2rsids), times = nsets)
  rsids <- unlist(ensr2rsids, use.names = FALSE)
  ensr_df <- data.frame(rsids, ensr)

  # Create a data frame from ensg2rsids
  nsets <- sapply(ensg2rsids, length)
  ensg <- rep(names(ensg2rsids), times = nsets)
  rsids <- unlist(ensg2rsids, use.names = FALSE)
  ensg_df <- data.frame(rsids, ensg)

  # Merge the data frames on rsids
  merged_df <- merge(ensr_df, ensg_df, by = "rsids")

  # Create the final list structure for ensr2ensg
  ensr2ensg <- split(merged_df$ensr, merged_df$ensg)
  ensr2ensg <- lapply(ensr2ensg, unique)
  empty <- sapply(ensr2ensg, function(x){ identical(x, character(0))})
  ensr2ensg <- ensr2ensg[!empty]
  saveRDS(ensr2ensg, file = file.path(GAlist$dirs["gsets"], "ensr2ensg.rds"))

  # Create the final list structure for ensg2ensr
  ensg2ensr <- split(merged_df$ensg, merged_df$ensr)
  ensg2ensr <- lapply(ensg2ensr, unique)
  empty <- sapply(ensg2ensr, function(x){ identical(x, character(0))})
  ensg2ensr <- ensg2ensr[!empty]
  saveRDS(ensg2ensr, file = file.path(GAlist$dirs["gsets"], "ensg2ensr.rds"))
 }

 # Drug databases
 drugdb <- fread(file.path(GAlist$dirs["drugdb"], "interactions.tsv"),
                 quote = "\"", data.table = FALSE)
 #hgnc <- fread("https://ftp.ebi.ac.uk/pub/databases/genenames/hgnc/tsv/hgnc_complete_set.txt", data.table=FALSE)
 hgnc <- fread("https://ftp.ebi.ac.uk/pub/databases/genenames/out_of_date_hgnc/tsv/hgnc_complete_set.txt", data.table=FALSE)
 hgnc2ensg <- hgnc$ensembl_gene_id
 names(hgnc2ensg) <- tolower(hgnc$hgnc_id)
 drug2hgnc <- split( drugdb$gene_concept_id, f=as.factor(drugdb$drug_name) )
 drug2ensg <- lapply(drug2hgnc,function(x){unique(na.omit(hgnc2ensg[x]))})
 str(drug2ensg)
 length(drug2ensg)
 drug2ensg <- drug2ensg[sapply(drug2ensg,length)>0]
 length(drug2ensg)
 saveRDS(drug2ensg,file=file.path(GAlist$dirs["gsets"],"drug2ensg.rds"))

 # Add atc codes
 #GAlist <- downloadDB(GAlist=GAlist, what="atc")
 # Add drug target data frame with ATC information to GAlist
 drug2ensg <- readRDS(file=file.path(GAlist$dirs["gsets"],"drug2ensg.rds"))
 #drug2ensg <- getSetsDB(GAlist = GAlist, feature = "DrugGenes")
 nreps <- sapply(drug2ensg,length)
 drugs <- rep(names(drug2ensg), times=nreps)
 ensg <- unlist(drug2ensg)
 ensg2drug <- split(drugs, f=as.factor(ensg))
 df <- data.frame(Drug=drugs, Target=ensg)
 df$ATC <- rep("Unknown",nrow(df))
 atc <- readRDS(file.path(GAlist$dirs["drugdb"],"atc.rds"))
 #has_atc <- match(tolower(df$Drug),tolower(GAlist$atc$name))
 #df$ATC[!is.na(has_atc)] <- as.character(GAlist$atc$code[has_atc[!is.na(has_atc)]])
 has_atc <- match(tolower(df$Drug),tolower(atc$name))
 df$ATC[!is.na(has_atc)] <- as.character(atc$code[has_atc[!is.na(has_atc)]])
 targets <- df
 saveRDS(targets, file=file.path(GAlist$dirs["gsets"],"targets.rds"))

 #GAlist$targets <- df
 #target <- GAlist$targets
 targets <- readRDS(file=file.path(GAlist$dirs["gsets"],"targets.rds"))
 targets <- targets[!duplicated(targets$Drug),]
 drug2atc <- targets$ATC
 names(drug2atc) <- targets$Drug
 saveRDS(drug2atc, file=file.path(GAlist$dirs["gsets"],"drug2atc.rds"))
 #GAlist$drug2atc <- drug2atc

 saveRDS(GAlist$map, file=file.path(GAlist$dirs["gsets"],"map.rds"))

 if("diseases"%in%what) {
  ensp <- names(GAlist$map$ensp2ensg)
  filenames <- c("human_disease_textmining_full.tsv.gz",
                 "human_disease_textmining_filtered.tsv.gz",
                 "human_disease_knowledge_full.tsv.gz",
                 "human_disease_knowledge_filtered.tsv.gz",
                 "human_disease_experiments_full.tsv.gz",
                 "human_disease_experiments_filtered.tsv.gz",
                 "human_disease_integrated_full.tsv.gz")
  for (file in filenames) {
   df <- fread(file.path(GAlist$dirs["gsets"],file), data.table=FALSE)
   df <- df[df[,1]%in%ensp,]
   disease2ensp <- split(df[,1],f=as.factor(as.character(df[,4])))
   sets <- mapSetsDB(disease2ensp,featureID=ensp,index=TRUE)
   disease2ensg <- lapply(sets,function(x) {unique(unlist(GAlist$map$ensp2ensg[x]))})
   ensg <- unlist(disease2ensg)
   disease <- rep(names(disease2ensg),times=sapply(disease2ensg,length))
   ensg2disease <- split(disease,f=as.factor(ensg))
   saveRDS(disease2ensp, file = file.path(GAlist$dirs["gsets"], paste0("disease2ensp_",gsub(".tsv.gz",".rds",file))))
   saveRDS(disease2ensg, file = file.path(GAlist$dirs["gsets"], paste0("disease2ensg_",gsub(".tsv.gz",".rds",file))))
   saveRDS(ensg2disease, file = file.path(GAlist$dirs["gsets"], paste0("ensg2disease_",gsub(".tsv.gz",".rds",file))))
  }
  return(GAlist)
 }

 if("atc"%in%what) {
  targets <- readRDS(file=file.path(GAlist$dirs["gsets"],"targets.rds"))
  targets <- targets[!duplicated(targets$Drug),]
  drug2atc <- targets$ATC
  names(drug2atc) <- targets$Drug
  #GAlist$drug2atc <- drug2atc
  drug2atc <- drug2atc[!drug2atc=="Unknown"]
  atcL1 <- substr(drug2atc, 1,1)
  atcL2 <- substr(drug2atc, 1,3)
  atcL3 <- substr(drug2atc, 1,4)
  atcL4 <- substr(drug2atc, 1,5)
  atcSets1 <- split(names(atcL1),f=atcL1)
  atcSets2 <- split(names(atcL2),f=atcL2)
  atcSets3 <- split(names(atcL3),f=atcL3)
  atcSets4 <- split(names(atcL4),f=atcL4)
  saveRDS(atcSets1, file = file.path(GAlist$dirs["gsets"], "atcSets1.rds"))
  saveRDS(atcSets2, file = file.path(GAlist$dirs["gsets"], "atcSets2.rds"))
  saveRDS(atcSets3, file = file.path(GAlist$dirs["gsets"], "atcSets3.rds"))
  saveRDS(atcSets4, file = file.path(GAlist$dirs["gsets"], "atcSets4.rds"))
  return(GAlist)
 }


 return(GAlist)
}


#' @export
#'
#' @title Build legacy marker sets from gene mappings
#'
#' @description Expands selected local feature-to-gene mappings through the existing ensg2rsids mapping.
#'
#' @param GAlist GACT database list containing directory paths, study metadata and mappings.
#' @param what Character vector selecting GO, reactome, string, stitch or drug mappings. NULL selects no mapping branch.
#' @param upstream,downstream,min_combined_score,min_interactions Legacy compatibility arguments, currently unused; the existing gene-to-marker mapping determines membership.
#'
#' @details Legacy interface. Use createMarkerSetsDB() for current preparation. Existing selected outputs can be overwritten.
#'
#' @return GAlist; selected marker-set RDS files are written to its gsets directory.
#' @export
createMarkerSetsDB0 <- function(GAlist = NULL, what=NULL,
                               upstream=35, downstream=10,
                               min_combined_score=900, min_interactions=5) {

 ensg2rsids <- readRDS(file=file.path(GAlist$dirs["gsets"],"ensg2rsids.rds"))

 files <- c(GO = "go", reactome = "reactome", string = "string", stitch = "stitch")
 for (kind in names(files)[names(files) %in% what]) {
  stem <- files[[kind]]
  input <- if (kind == "GO") "go.rds" else paste0(stem, "2ensg.rds")
  fset <- readRDS(file.path(GAlist$dirs["gsets"], input))
  sets <- .gact_expand_gene_membership(fset, ensg2rsids, use.names = TRUE)
  saveRDS(sets, file.path(GAlist$dirs["gsets"], paste0(stem, "2rsids.rds")))
 }

 if("drug"%in%what) {

  drug2ensg <- readRDS(file=file.path(GAlist$dirs["gsets"],"drug2ensg.rds"))
  string2ensg <- readRDS(file=file.path(GAlist$dirs["gsets"],"string2ensg.rds"))
  drug2ensp <- lapply(drug2ensg,function(x){na.omit(unlist(GAlist$map$ensg2ensp[x]))})
  drug2string2ensg <- lapply(drug2ensp,function(x){na.omit(unlist(string2ensg[x]))})
  drug2string2ensg <- lapply(drug2string2ensg, function(x){unique(x)})
  for(i in 1:length(drug2string2ensg)) {
   drug2string2ensg[[i]] <- unique(c(drug2ensg[[i]], drug2string2ensg[[i]]))
  }
  saveRDS(drug2string2ensg,file=file.path(GAlist$dirs["gsets"],"drug2string2ensg.rds"))

  ensg2rsids <- readRDS(file.path(GAlist$dirs["gsets"], "ensg2rsids.rds"))

  drug2rsids <- lapply(drug2ensg,function(x){unique(unlist(ensg2rsids[x]))})
  drug2rsids <- drug2rsids[!sapply(drug2rsids,is.null)]
  saveRDS(drug2rsids,file=file.path(GAlist$dirs["gsets"],"drug2rsids.rds"))

  drug2string2rsids <- lapply(drug2string2ensg,function(x){unique(unlist(ensg2rsids[x]))})
  drug2string2rsids <- drug2string2rsids[!sapply(drug2string2rsids,is.null)]
  saveRDS(drug2string2rsids,file=file.path(GAlist$dirs["gsets"],"drug2string2rsids.rds"))
 }

 return(GAlist)
}
