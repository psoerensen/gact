#' Create database for genomic association of complex traits (gact)
#'
#' This function sets up a directory structure for a genomic database and initializes
#' a list to manage the database. It is intended for internal use.
#'
#' @param version The name/version of the database.
#' @param dbdir The root directory for the database.
#' @return A list providing information and infrastructure of the genomic database.
#' @noRd

createDB_old <- function(version = NULL, dbdir = NULL) {
 # Validate required inputs
 if (is.null(version)) stop("Please include a database name using the version argument")

 # Normalize and check directory path
 dbdir <- normalizePath(file.path(dbdir, version), winslash = "/", mustWork = FALSE)
 if (dir.exists(dbdir)) stop(paste("Directory:", dbdir, "already exists"))

 # Create database directory structure
 dir.create(dbdir)
 dirnames <- c("glist", "gstat", "gsets", "gsea", "gbayes", "gtex", "gwas",
               "ldsc", "marker", "drugdb", "download", "script", "vep")
 dirs <- setNames(file.path(dbdir, dirnames), dirnames)
 lapply(dirs, dir.create)

 # Initialize GAlist
 features <- c("Markers", "Genes", "Proteins", "GO", "Pathways", "ProteinComplexes", "ChemicalComplexes", "GTEx", "GWAS")
 GAlist <- list(version = version, dbdir = dbdir, dirs = dirs, features = features)

 return(GAlist)
}


#' Download database components for genomic associations
#'
#' This function facilitates downloading various components of a genomic
#' associations database. It allows selective downloading of different
#' sections such as genetic marker information, gene sets, GSEA summary
#' statistics, and other genomic data. The data is fetched from specified
#' sources and stored in a structured format.
#'
#' @param GAlist A list object containing the structure and paths needed for the database.
#' @param what A character string specifying the type of data to download.
#'             Possible values include "db", "gsets", "gsea", "gstat",
#'             "gbayes", "gwascatalog", "ensembl", "reactome", "string",
#'             "stitch", "pubmed", "dgi", "drugbank", "atc", and others.
#' @param min_combined_score Minimum combined score for filtering (applicable if relevant).
#' @param min_interactions Minimum number of interactions for filtering (applicable if relevant).
#'
#' @details Legacy interface. Use downloadDB() for current releases. This function retains historical resource URLs, file layouts and legacy-only choices.
#'
#' @return The updated GAlist object, including paths to the downloaded files.
#'
#' @examples
#' \dontrun{
#'   GAlist <- downloadDB(GAlist, what = "gsets")
#' }
#'
#' @export
downloadDB_old <- function(GAlist=NULL, what=NULL, min_combined_score=900,  min_interactions=5) {

 #options(download.file.method="libcurl", url.method="libcurl", timeout=600)
 if(is.null(what)) stop("Please specify what to download e.g. what=gsets")

 if(what=="annotation") {
  message("Downloading annotation sets")
  download_zenodo(doi = "10.5281/zenodo.14234857", path=GAlist$dirs["gsets"], parallel = FALSE)
  dest <- file.path(GAlist$dirs["gsets"],"hsa.0.0.1.zip")
  Sys.sleep(1)
  unzip(dest, exdir=GAlist$dirs["gsets"])
  GAlist$map <- readRDS(file.path(GAlist$dirs["gsets"],"map.rds"))
 }

 # if(what=="gsets") {
 #  message("Downloading annotation sets")
 #  download_zenodo(doi = "10.5281/zenodo.10462983", path=GAlist$dirs["gsets"])
 #  gsetsNames <- list.files(file.path(GAlist$dirs["gsets"]), pattern=".rds")
 #  GAlist$mapfiles <- list.files(file.path(GAlist$dirs["gsets"]), pattern=".rds", full.names=TRUE)
 #  names(GAlist$mapfiles) <- gsub(".rds","", gsetsNames)
 # }

 if(what=="gsea") {
  message("Downloading gsea summary statistics")
  download_zenodo(doi = "10.5281/zenodo.10462484", path=GAlist$dirs["gsea"], parallel = FALSE)
 }

 if(what=="gstat") {
  message("Downloading GWAS summary statistics")
  download_zenodo(doi = "10.5281/zenodo.10462495", path=GAlist$dirs["gstat"], parallel = FALSE)
  GAlist <- .gact_read_downloaded_studies(GAlist)
 }

 if(what=="marker") {
  message("Downloading marker information")
  download_zenodo(doi = "10.5281/zenodo.10462385", path=GAlist$dirs["marker"], parallel = FALSE)
  markers <- fread(file.path(GAlist$dirs["marker"],"markers.txt.gz"),
                   data.table=FALSE)
  GAlist$rsids <- markers$rsids
  cpra <- paste(markers$chr,
                markers$pos,
                markers$ea,
                markers$nea,sep="_")
  fwrite(data.frame(cpra = cpra), col.names = FALSE,
         file = file.path(GAlist$dirs["marker"], "cpra.txt"))
 }

 if(what=="ensembl") {
  message("Downloading ensembl information")
  files <- .gact_legacy_ensembl_files()
  .gact_download_legacy_ensembl(files$url, GAlist$dirs["gsets"], files$legacy_name)
 }

 if(what=="pubmed") {
  message("Downloading files from pubmed")
  url <- "https://ftp.ncbi.nih.gov/gene/DATA/gene2pubmed.gz"
  destfile <- file.path(GAlist$dirs["gsets"],"gene2pubmed.gz")
  download.file(url=url, mode = "wb", dest=destfile)
 }

 if(what=="diseases") {
  message("Downloading files from diseases")
  url <- "https://download.jensenlab.org/human_disease_textmining_full.tsv"
  destfile <- file.path(GAlist$dirs["gsets"],gsub("https://download.jensenlab.org/","",url))
  download.file(url=url, mode = "wb", dest=destfile)
  Sys.sleep(1)
  gzip(destfile)

  url <- "https://download.jensenlab.org/human_disease_textmining_filtered.tsv"
  destfile <- file.path(GAlist$dirs["gsets"],gsub("https://download.jensenlab.org/","",url))
  download.file(url=url, mode = "wb", dest=destfile)
  Sys.sleep(1)
  gzip(destfile)

  url <- "https://download.jensenlab.org/human_disease_knowledge_full.tsv"
  destfile <- file.path(GAlist$dirs["gsets"],gsub("https://download.jensenlab.org/","",url))
  download.file(url=url, mode = "wb", dest=destfile)
  Sys.sleep(1)
  gzip(destfile)

  url <- "https://download.jensenlab.org/human_disease_knowledge_filtered.tsv"
  destfile <- file.path(GAlist$dirs["gsets"],gsub("https://download.jensenlab.org/","",url))
  download.file(url=url, mode = "wb", dest=destfile)
  Sys.sleep(1)
  gzip(destfile)

  url <- "https://download.jensenlab.org/human_disease_experiments_full.tsv"
  destfile <- file.path(GAlist$dirs["gsets"],gsub("https://download.jensenlab.org/","",url))
  download.file(url=url, mode = "wb", dest=destfile)
  Sys.sleep(1)
  gzip(destfile)

  url <- "https://download.jensenlab.org/human_disease_experiments_filtered.tsv"
  destfile <- file.path(GAlist$dirs["gsets"],gsub("https://download.jensenlab.org/","",url))
  download.file(url=url, mode = "wb", dest=destfile)
  Sys.sleep(1)
  gzip(destfile)

  url <- "https://download.jensenlab.org/human_disease_integrated_full.tsv"
  destfile <- file.path(GAlist$dirs["gsets"],gsub("https://download.jensenlab.org/","",url))
  download.file(url=url, mode = "wb", dest=destfile)
  Sys.sleep(1)
  gzip(destfile)
 }

 if(what=="tiga") {
  url <- "https://unmtid-shinyapps.net/download/TIGA/latest/tiga_gene-trait_provenance.tsv"
  destfile <- file.path(GAlist$dirs["gsets"],gsub("https://unmtid-shinyapps.net/download/TIGA/latest/","",url))
  download.file(url=url, mode = "wb", dest=destfile)
  Sys.sleep(1)
  gzip(destfile)

  url <- "https://unmtid-shinyapps.net/download/TIGA/latest/tiga_gene-trait_stats.tsv"
  destfile <- file.path(GAlist$dirs["gsets"],gsub("https://unmtid-shinyapps.net/download/TIGA/latest/","",url))
  download.file(url=url, mode = "wb", dest=destfile)
  Sys.sleep(1)
  gzip(destfile)

  url <- "https://unmtid-shinyapps.net/download/TIGA/latest/tiga_genes.tsv"
  destfile <- file.path(GAlist$dirs["gsets"],gsub("https://unmtid-shinyapps.net/download/TIGA/latest/","",url))
  download.file(url=url, mode = "wb", dest=destfile)
  Sys.sleep(1)
  gzip(destfile)

  url <- "https://unmtid-shinyapps.net/download/TIGA/latest/tiga_traits.tsv"
  destfile <- file.path(GAlist$dirs["gsets"],gsub("https://unmtid-shinyapps.net/download/TIGA/latest/","",url))
  download.file(url=url, mode = "wb", dest=destfile)
  Sys.sleep(1)
  gzip(destfile)
 }

 if(what=="pubchem") {
  #https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2244/xrefs/PubMedID/TXT
  #https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/CURRENT-Full/
 }

 if(what=="string") {
  message("Downloading files from string")
  url <- "https://stringdb-downloads.org/download/protein.links.v12.0/9606.protein.links.v12.0.txt.gz"
  destfile <- file.path(GAlist$dirs["gsets"],"9606.protein.links.v12.0.txt.gz")
  download.file(url=url, mode = "wb", dest=destfile)
 }

 if(what=="stitch") {
  message("Downloading files from stitch")
  url <- "http://stitch.embl.de/download/protein_chemical.links.v5.0/9606.protein_chemical.links.v5.0.tsv.gz"
  destfile <- file.path(GAlist$dirs["gsets"],"9606.protein_chemical.links.v5.0.tsv.gz")
  download.file(url=url, mode = "wb", dest=destfile)
 }

 if(what=="gbayes") {
  message("Downloading gbayes files")
  download_zenodo(doi = "10.5281/zenodo.10462421", path=GAlist$dirs["gbayes"], parallel = FALSE)
 }

 # if(what=="1000G-LDscores") {
 #
 #  # This is a gzipped copy of the European LD scores from 1000 Genomes provided by the Alkes Group,
 #  # originally available at https://data.broadinstitute.org/alkesgroup/LDSCORE/eur_w_ld_chr.tar.bz2.
 #
 #  download_zenodo(doi = "10.5281/zenodo.8182036", path=GAlist$dirs["marker"])
 #  tarfile <- file.path(GAlist$dirs["marker"],"eur_w_ld_chr.tar.gz")
 #  exdir <- file.path(GAlist$dirs["marker"],"ldscores")
 #  untar(tarfile=tarfile, exdir = exdir)
 #
 #  markers <- NULL
 #  for ( chr in 1:22) {
 #   filename <- file.path(GAlist$dirs["marker"],"ldscores", "eur_w_ld_chr",paste0(chr,".l2.ldscore.gz"))
 #   markers <- rbind(markers,fread(filename, data.table=FALSE))
 #  }
 #  colnames(markers) <- c("chr","rsids","pos","map","eaf", "ldscores")
 #  fwrite(markers, file.path(GAlist$dirs["marker"], "markers_1000G_eur_w_ld.txt.gz"))
 #
 # }


 if(what=="1000G") {
  message("Downloading 1000G files")
  download_zenodo(doi = "10.5281/zenodo.10462403", path=GAlist$dirs["marker"], parallel = FALSE)
  dest <- file.path(GAlist$dirs["marker"],"1000G_EUR_Phase3_plink.zip")
  unzip(dest, exdir=GAlist$dirs["marker"])

  download_zenodo(doi = "10.5281/zenodo.14141438", path=GAlist$dirs["marker"], parallel = FALSE)
  dest <- file.path(GAlist$dirs["marker"],"g1000_eur.zip")
  unzip(dest, exdir=GAlist$dirs["marker"])

  download_zenodo(doi = "10.5281/zenodo.14141523", path=GAlist$dirs["marker"], parallel = FALSE)
  dest <- file.path(GAlist$dirs["marker"],"g1000_eas.zip")
  unzip(dest, exdir=GAlist$dirs["marker"])

  download_zenodo(doi = "10.5281/zenodo.14141597", path=GAlist$dirs["marker"], parallel = FALSE)
  dest <- file.path(GAlist$dirs["marker"],"g1000_sas.zip")
  unzip(dest, exdir=GAlist$dirs["marker"])

  download_zenodo(doi = "10.5281/zenodo.14141774", path=GAlist$dirs["marker"], parallel = FALSE)
  dest <- file.path(GAlist$dirs["marker"],"g1000_afr.zip")
  unzip(dest, exdir=GAlist$dirs["marker"])

  download_zenodo(doi = "10.5281/zenodo.14141885", path=GAlist$dirs["marker"], parallel = FALSE)
  dest <- file.path(GAlist$dirs["marker"],"g1000_amr.zip")
  unzip(dest, exdir=GAlist$dirs["marker"])

  #url <- "https://ctg.cncr.nl/software/MAGMA/ref_data/g1000_eur.zip"
  #url <- "https://ctg.cncr.nl/software/MAGMA/ref_data/g1000_afr.zip"
  #url <- "https://ctg.cncr.nl/software/MAGMA/ref_data/g1000_eas.zip"
  #url <- "https://ctg.cncr.nl/software/MAGMA/ref_data/g1000_sas.zip"
  #url <- "https://ctg.cncr.nl/software/MAGMA/ref_data/g1000_amr.zip"

 }

 if(what=="vep") {
  #message("Downloading vep files")
  message("Not implemented yet")

  # rsids <- GAlist$rsids
  # rs2vep_list <- list()  # Store data frames temporarily
  #
  # # Define columns to retain
  # cls <- c("#Uploaded_variation", "SIFT", "PolyPhen", "LOEUF", "CADD_PHRED")
  #
  # # Read chromosome-specific VEP files
  # files <- paste0(file.path(GAlist$dbdir, "vep"), "/vep", sprintf("%02d", 1:22), ".txt.gz")
  # for (i in seq_along(files)) {
  #  df <- fread(files[i], data.table = FALSE, na.strings = "-")
  #  rws <- df[,"#Uploaded_variation"] %in% rsids
  #  df <- df[rws,cls]
  #  df <- df[!duplicated(df[,1]),]
  #  rs2vep_list[[i]] <- df
  #  print(paste("Finished processing chromosome", i))
  # }
  #
  # # Combine all chromosome data into one data frame
  # rs2vep <- do.call(rbind, rs2vep_list)
  # colnames(rs2vep) <- c("rsids","sift","polyphen","loeuf","cadd")
  #
  # sift <- gsub(".*\\(([^)]+)\\).*", "\\1", rs2vep[,2])
  # rs2vep[,2] <- as.numeric(sift)
  #
  # polyphen <- gsub(".*\\(([^)]+)\\).*", "\\1", rs2vep[,3])
  # rs2vep[,3] <- as.numeric(polyphen)
  #
  # rownames(rs2vep) <- rs2vep$rsids
  # rs2vep <- rs2vep[,2:5]
  #
  # saveRDS(rs2vep, file.path(GAlist$dirs["gsets"],"rs2vep.rds"))
  #
  # options(download.file.method="libcurl", url.method="libcurl", timeout=3000)
  #
  # url <- "https://ftp.ensembl.org/pub/release-112/variation/vep/homo_sapiens_vep_112_GRCh37.tar.gz"
  # dbdir <- file.path(GAlist$dbdir, "vep")
  # if(!dir.exists(dbdir)) dir.create(dbdir)
  # dest <- file.path(GAlist$dbdir, "vep/homo_sapiens_vep_112_GRCh37.tar")
  # download.file(url=url,dest=dest, mode="wb")
  # untar(tarfile=dest,exdir = dbdir)

 }

 if(what=="clinvar") {
  message("Downloading files from clinvar")
  url <- "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
  destfile <- file.path(GAlist$dirs["gsets"],"variant_summary.txt.gz")
  download.file(url=url, mode = "wb", dest=destfile)
 }


 if(what=="gtex") {
  message("Downloading gtex files")

  options(download.file.method="libcurl", url.method="libcurl", timeout=600)

  url <- "https://storage.googleapis.com/adult-gtex/bulk-qtl/v7/single-tissue-cis-qtl/GTEx_Analysis_v7_eQTL.tar.gz"
  dbdir <- file.path(GAlist$dbdir, "gtex")
  dest <- file.path(GAlist$dbdir, "gtex/GTEx_Analysis_v7_eQTL.tar")
  download.file(url=url,dest=dest, mode="wb")
  untar(tarfile=dest,exdir = dbdir)

  url <- "https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL.tar"
  dbdir <- file.path(GAlist$dbdir, "gtex")
  dest <- file.path(GAlist$dbdir, "gtex/GTEx_Analysis_v8_eQTL.tar")
  download.file(url=url,dest=dest, mode="wb")
  untar(tarfile=dest,exdir = dbdir)
 }

 if(what=="gwascatalog") {
  message("Downloading gwascatalog files")
  options(download.file.method="libcurl", url.method="libcurl", timeout=600)
  dbdir <- file.path(GAlist$dbdir, "gwas")
  if(!dir.exists(dbdir)) dir.create(dbdir)
  #file_studies <- "http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2023/04/25/gwas-catalog-studies_ontology-annotated.tsv"
  file_studies <- "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-studies.tsv"
  destfile <- file.path(dbdir, "gwas-catalog-studies.tsv")
  download.file(file_studies, destfile = destfile, mode = "wb")
  #file_gwas <- "http://ftp.ebi.ac.uk/pub/databases/gwas/releases/2023/04/25/gwas-catalog-associations_ontology-annotated.tsv"
  file_gwas <- "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated.tsv"

  destfile <- file.path(dbdir, "gwas-catalog-associations_ontology-annotated.tsv")
  download.file(file_gwas, destfile = destfile, mode = "wb")
  #GAlist$gwasfiles <- c("gwas-catalog-studies_ontology-annotated.tsv","gwas-catalog-associations_ontology-annotated.tsv")
 }

 if(what=="reactome") {
  message("Downloading reactome files")

  url <- "https://reactome.org/download/current/ReactomePathways.txt"
  destfile <- file.path(GAlist$dirs["gsets"],"ReactomePathways.txt")
  download.file(url=url, mode = "wb", dest=destfile)

  url <- "https://reactome.org/download/current/Ensembl2Reactome.txt"
  destfile <- file.path(GAlist$dirs["gsets"],"Ensembl2Reactome.txt")
  download.file(url=url, mode = "wb", dest=destfile)

 }


 if(what=="dgi") {
  message("Downloading files from dgidb")
  message("Downloading Drug Gene Interaction database")
  url_db <- "https://www.dgidb.org/data/2023-Dec/interactions.tsv"
  destfile <- file.path(GAlist$dirs["drugdb"],"interactions.tsv")
  download.file(url=url_db, mode = "wb", dest=destfile)
  url_db <- "https://www.dgidb.org/data/2023-Dec/genes.tsv"
  destfile <- file.path(GAlist$dirs["drugdb"],"genes.tsv")
  download.file(url=url_db, mode = "wb", dest=destfile)
  url_db <- "https://www.dgidb.org/data/2023-Dec/drugs.tsv"
  destfile <- file.path(GAlist$dirs["drugdb"],"drugs.tsv")
  download.file(url=url_db, mode = "wb", dest=destfile)
  url_db <- "https://www.dgidb.org/data/2023-Dec/categories.tsv"
  destfile <- file.path(GAlist$dirs["drugdb"],"categories.tsv")
  download.file(url=url_db, mode = "wb", dest=destfile)
 }

 if(what=="drugbank") {
  setwd(GAlist$dirs["drugdb"])
  url <- "https://www.dropbox.com/s/2rf7plojpkmy18z/drugid2drugname.rds?dl=1"
  file_drugbank <- file.path(GAlist$dirs["drugdb"],"drugid2drugname.rds")
  download.file(url, destfile = file_drugbank, mode = "wb")
  GAlist$drugbank <- readRDS(file=file_drugbank)
 }

 if(what=="atc") {
  message("Downloading atc information")
  # Add targets to GAlist
  df <- fread("https://www.dropbox.com/s/n5ehglmhhs0kcue/WHO%20ATC-DDD%202023-03-28.csv?dl=1",data.table = FALSE)
  atc <- NULL
  atc$code <- df$atc_code
  atc$name <- df$atc_name
  names(atc$code) <- atc$name
  names(atc$name) <- atc$code
  # GAlist$atc <- NULL
  # GAlist$atc$code <- df$atc_code
  # GAlist$atc$name <- df$atc_name
  # names(GAlist$atc$code) <- GAlist$atc$name
  # names(GAlist$atc$name) <- GAlist$atc$code
  saveRDS(atc, file.path(GAlist$dirs["drugdb"],"atc.rds"))

  # # Add drug target data frame with ATC information to GAlist
  # drug2ensg <- readRDS(file=file.path(GAlist$dirs["gsets"],"drug2ensg.rds"))
  # #drug2ensg <- getSetsDB(GAlist = GAlist, feature = "DrugGenes")
  # nreps <- sapply(drug2ensg,length)
  # drugs <- rep(names(drug2ensg), times=nreps)
  # ensg <- unlist(drug2ensg)
  # ensg2drug <- split(drugs, f=as.factor(ensg))
  # df <- data.frame(Drug=drugs, Target=ensg)
  #   df$ATC <- rep("Unknown",nrow(df))
  # has_atc <- match(tolower(df$Drug),tolower(GAlist$atc$name))
  # df$ATC[!is.na(has_atc)] <- as.character(GAlist$atc$code[has_atc[!is.na(has_atc)]])
  # GAlist$targets <- df
  # target <- GAlist$targets
  # target <- target[!duplicated(target$Drug),]
  # drug2atc <- target$ATC
  # names(drug2atc) <- target$Drug
  # GAlist$drug2atc <- drug2atc
 }

 return(GAlist)
}
#' Download database components for genomic associations (with logging)
#'
#' This function downloads the various components of a genomic associations
#' database and logs metadata for each operation via an external `log_download()`
#' helper function.
#'
#' @param GAlist A list object containing the structure and paths needed for the database.
#' @param what A character string specifying which data type to download.
#' @param min_combined_score Minimum combined score for filtering STRING/STITCH data.
#' @param min_interactions Minimum number of interactions for filtering STRING/STITCH data.
#'
#' @details Legacy interface. Use downloadDB() for current releases. This function retains its historical URLs and output conventions.
#'
#' @return The updated GAlist object with file paths and GAlist$downloads updated.
#' @export
downloadDB_v0 <- function(GAlist = NULL, what = NULL,
                          min_combined_score = 900, min_interactions = 5) {

 if (is.null(what)) stop("Please specify what to download, e.g. what='gsets'")

 # Ensure timeout and libcurl settings
 options(download.file.method = "libcurl", url.method = "libcurl", timeout = 3000)

 # --------------------------------------------------------------------
 # Annotation (Zenodo)
 # --------------------------------------------------------------------
 if (what == "annotation") {
  dest <- GAlist$dirs["gsets"]
  doi <- "10.5281/zenodo.14234857"
  message("Downloading annotation sets")
  tryCatch({
   download_zenodo(doi = doi, path = dest, parallel = TRUE)
   zipfile <- file.path(dest, "hsa.0.0.1.zip")
   Sys.sleep(1)
   unzip(zipfile, exdir = dest)
   GAlist$map <- readRDS(file.path(dest, "map.rds"))
   GAlist <- log_download(GAlist, what, "Zenodo", doi, dest, "success", "Annotation sets downloaded")
  }, error = function(e) {
   GAlist <- log_download(GAlist, what, "Zenodo", doi, dest, "failed", e$message)
  })
 }

 # --------------------------------------------------------------------
 # Marker information (Zenodo)
 # --------------------------------------------------------------------
 if (what == "marker") {
  dest <- GAlist$dirs["marker"]
  doi <- "10.5281/zenodo.10462385"
  message("Downloading marker information")
  tryCatch({
   download_zenodo(doi = doi, path = dest, parallel = TRUE)
   markers <- fread(file.path(dest, "markers.txt.gz"), data.table = FALSE)
   GAlist$rsids <- markers$rsids
   cpra <- paste(markers$chr, markers$pos, markers$ea, markers$nea, sep = "_")
   fwrite(data.frame(cpra = cpra), col.names = FALSE, file = file.path(dest, "cpra.txt"))
   GAlist <- log_download(GAlist, what, "Zenodo", doi, dest, "success", "Marker data downloaded")
  }, error = function(e) {
   GAlist <- log_download(GAlist, what, "Zenodo", doi, dest, "failed", e$message)
  })
 }

 # --------------------------------------------------------------------
 # GSEA (Zenodo)
 # --------------------------------------------------------------------
 if (what == "gsea") {
  dest <- GAlist$dirs["gsea"]
  doi <- "10.5281/zenodo.10462484"
  message("Downloading GSEA summary statistics")
  tryCatch({
   download_zenodo(doi = doi, path = dest, parallel = TRUE)
   GAlist <- log_download(GAlist, what, "Zenodo", doi, dest, "success", "GSEA statistics downloaded")
  }, error = function(e) {
   GAlist <- log_download(GAlist, what, "Zenodo", doi, dest, "failed", e$message)
  })
 }

 # --------------------------------------------------------------------
 # GWAS summary statistics (Zenodo)
 # --------------------------------------------------------------------
 if (what == "gstat") {
  dest <- GAlist$dirs["gstat"]
  doi <- "10.5281/zenodo.10462495"
  message("Downloading GWAS summary statistics")
  tryCatch({
   download_zenodo(doi = doi, path = dest, parallel = TRUE)
   GAlist <- .gact_read_downloaded_studies(GAlist)
   GAlist <- log_download(GAlist, what, "Zenodo", doi, dest, "success", "GWAS summary statistics downloaded")
  }, error = function(e) {
   GAlist <- log_download(GAlist, what, "Zenodo", doi, dest, "failed", e$message)
  })
 }

 # --------------------------------------------------------------------
 # Bayesian statistics results (Zenodo)
 # --------------------------------------------------------------------
 if (what == "gbayes") {
  dest <- GAlist$dirs["gbayes"]
  doi <- "10.5281/zenodo.10462421"
  message("Downloading gbayes files")
  tryCatch({
   download_zenodo(doi = doi, path = dest, parallel = TRUE)
   GAlist <- log_download(GAlist, what, "Zenodo", doi, dest, "success", "gbayes results downloaded")
  }, error = function(e) {
   GAlist <- log_download(GAlist, what, "Zenodo", doi, dest, "failed", e$message)
  })
 }

 # --------------------------------------------------------------------
 # Ensembl
 # --------------------------------------------------------------------
 if (what == "ensembl") {
  #dest <- GAlist$dirs["gsets"]
  dest <- GAlist$dirs["ensembl"]
  if (!dir.exists(dest)) dir.create(dest)
  urls <- .gact_legacy_ensembl_files()$url
  message("Downloading Ensembl GTF and regulatory data")
  tryCatch({
   .gact_download_legacy_ensembl(urls, dest, basename(urls))
   GAlist <- log_download(GAlist, what, "Ensembl FTP", paste(urls, collapse = "; "), dest, "success", "Ensembl files downloaded")
  }, error = function(e) {
   GAlist <- log_download(GAlist, what, "Ensembl FTP", paste(urls, collapse = "; "), dest, "failed", e$message)
  })
 }

 # --------------------------------------------------------------------
 # STRING
 # --------------------------------------------------------------------
 if (what == "string") {
  #dest <- GAlist$dirs["gsets"]
  dest <- GAlist$dirs["string"]
  if (!dir.exists(dest)) dir.create(dest)
  url <- "https://stringdb-downloads.org/download/protein.links.v12.0/9606.protein.links.v12.0.txt.gz"
  message("Downloading STRING v12.0 data")
  tryCatch({
   download.file(url, file.path(dest, basename(url)), mode = "wb")
   GAlist <- log_download(GAlist, what, "STRING", url, dest, "success", "STRING v12.0 network downloaded")
  }, error = function(e) {
   GAlist <- log_download(GAlist, what, "STRING", url, dest, "failed", e$message)
  })
 }

 # --------------------------------------------------------------------
 # STITCH
 # --------------------------------------------------------------------
 if (what == "stitch") {
  #dest <- GAlist$dirs["gsets"]
  dest <- GAlist$dirs["stitch"]
  if (!dir.exists(dest)) dir.create(dest)
  url <- "http://stitch.embl.de/download/protein_chemical.links.v5.0/9606.protein_chemical.links.v5.0.tsv.gz"
  message("Downloading STITCH v5.0 data")
  tryCatch({
   download.file(url, file.path(dest, basename(url)), mode = "wb")
   GAlist <- log_download(GAlist, what, "STITCH", url, dest, "success", "STITCH protein\u2013chemical links downloaded")
  }, error = function(e) {
   GAlist <- log_download(GAlist, what, "STITCH", url, dest, "failed", e$message)
  })
 }

 # --------------------------------------------------------------------
 # Reactome
 # --------------------------------------------------------------------
 if (what == "reactome") {
  #dest <- GAlist$dirs["gsets"]
  dest <- GAlist$dirs["reactome"]
  if (!dir.exists(dest)) dir.create(dest)
  urls <- c(
   "https://reactome.org/download/current/ReactomePathways.txt",
   "https://reactome.org/download/current/Ensembl2Reactome.txt"
  )
  message("Downloading Reactome pathway mappings")
  tryCatch({
   for (u in urls) download.file(u, file.path(dest, basename(u)), mode = "wb")
   GAlist <- log_download(GAlist, what, "Reactome", paste(urls, collapse = "; "), dest, "success", "Reactome pathway data downloaded")
  }, error = function(e) {
   GAlist <- log_download(GAlist, what, "Reactome", paste(urls, collapse = "; "), dest, "failed", e$message)
  })
 }

 # --------------------------------------------------------------------
 # DGIdb
 # --------------------------------------------------------------------
 if (what == "dgi") {
  dest <- GAlist$dirs["drugdb"]
  if (!dir.exists(dest)) dir.create(dest)
  base <- "https://www.dgidb.org/data/2023-Dec"
  urls <- paste0(base, "/", c("interactions.tsv", "genes.tsv", "drugs.tsv", "categories.tsv"))
  message("Downloading DGIdb drug\u2013gene interaction data")
  tryCatch({
   for (u in urls) download.file(u, file.path(dest, basename(u)), mode = "wb")
   GAlist <- log_download(GAlist, what, "DGIdb", paste(urls, collapse = "; "), dest, "success", "DGIdb files downloaded")
  }, error = function(e) {
   GAlist <- log_download(GAlist, what, "DGIdb", paste(urls, collapse = "; "), dest, "failed", e$message)
  })
 }

 # --------------------------------------------------------------------
 # GTEx (v7 + v8)
 # --------------------------------------------------------------------
 if (what == "gtex") {
  dest <- GAlist$dirs["gtex"]
  if (!dir.exists(dest)) dir.create(dest)
  urls <- c(
   "https://storage.googleapis.com/adult-gtex/bulk-qtl/v7/single-tissue-cis-qtl/GTEx_Analysis_v7_eQTL.tar.gz",
   "https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL.tar"
  )
  message("Downloading GTEx eQTL data (v7 and v8)")
  tryCatch({
   for (u in urls) {
    destfile <- file.path(dest, basename(u))
    download.file(u, destfile, mode = "wb")
    untar(destfile, exdir = dest)
   }
   GAlist <- log_download(GAlist, what, "GTEx", paste(urls, collapse = "; "), dest, "success", "GTEx eQTLs downloaded and extracted")
  }, error = function(e) {
   GAlist <- log_download(GAlist, what, "GTEx", paste(urls, collapse = "; "), dest, "failed", e$message)
  })
 }

 # --------------------------------------------------------------------
 # GWAS Catalog (EBI)
 # --------------------------------------------------------------------
 if (what == "gwascatalog") {
  #dest <- file.path(GAlist$dbdir, "gwas")
  dest <- file.path(GAlist$dbdir, "gwascatalog")
  if (!dir.exists(dest)) dir.create(dest)
  urls <- c(
   "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-studies.tsv",
   #"https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated.tsv"
   "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated-full.zip",
   "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-ancestry.tsv"
  )
  message("Downloading GWAS Catalog data")
  tryCatch({
   for (u in urls) download.file(u, destfile = file.path(dest, basename(u)), mode = "wb")
   GAlist <- log_download(GAlist, what, "EBI GWAS Catalog", paste(urls, collapse = "; "), dest, "success", "GWAS Catalog data downloaded")
  }, error = function(e) {
   GAlist <- log_download(GAlist, what, "EBI GWAS Catalog", paste(urls, collapse = "; "), dest, "failed", e$message)
  })
 }

 # --------------------------------------------------------------------
 # ATC classification
 # --------------------------------------------------------------------
 if (what == "atc") {
  dest <- GAlist$dirs["drugdb"]
  url <- "https://www.dropbox.com/s/n5ehglmhhs0kcue/WHO%20ATC-DDD%202023-03-28.csv?dl=1"
  message("Downloading WHO ATC classification")
  tryCatch({
   df <- fread(url, data.table = FALSE)
   atc <- list(code = df$atc_code, name = df$atc_name)
   names(atc$code) <- atc$name
   names(atc$name) <- atc$code
   saveRDS(atc, file.path(dest, "atc.rds"))
   GAlist <- log_download(GAlist, what, "WHO ATC", url, dest, "success", "ATC data downloaded")
  }, error = function(e) {
   GAlist <- log_download(GAlist, what, "WHO ATC", url, dest, "failed", e$message)
  })
 }

 # --------------------------------------------------------------------
 # 1000 Genomes reference panels (Zenodo)
 # --------------------------------------------------------------------
 if (what == "1000G") {
  message("Downloading 1000 Genomes reference data")

  dest <- GAlist$dirs["marker"]

  # Define DOIs and expected zip names explicitly
  refs <- data.frame(
   name = c("1000G_EUR_Phase3_plink", "g1000_eur", "g1000_eas",
            "g1000_sas", "g1000_afr", "g1000_amr"),
   doi  = c("10.5281/zenodo.10462403",
            "10.5281/zenodo.14141438",
            "10.5281/zenodo.14141523",
            "10.5281/zenodo.14141597",
            "10.5281/zenodo.14141774",
            "10.5281/zenodo.14141885"),
   stringsAsFactors = FALSE
  )

  for (i in seq_len(nrow(refs))) {
   nm  <- refs$name[i]
   doi <- refs$doi[i]

   message(" - Downloading ", nm, " (Zenodo ", doi, ")")

   tryCatch({
    # Download from Zenodo
    files_downloaded <- download_zenodo(doi = doi, path = dest, parallel = FALSE)

    # If download_zenodo() returns files, check what we got
    if (is.character(files_downloaded) && length(files_downloaded) > 0) {
     zipfile <- files_downloaded[grep("\\.zip$", files_downloaded)]
    } else {
     # Fallback: assume file name based on known pattern
     zipfile <- file.path(dest, paste0(nm, ".zip"))
    }

    # Ensure file exists
    if (length(zipfile) > 0 && file.exists(zipfile)) {
     unzip(zipfile, exdir = dest)
     message("   \u2713 Unzipped: ", basename(zipfile))
    } else {
     warning("   \u26a0 No zip file found for ", nm)
    }

    GAlist <- log_download(
     GAlist,
     what = "1000G",
     source = "Zenodo",
     urls = doi,
     dest_path = dest,
     status = "success",
     message = paste(nm, "reference panel downloaded and unpacked")
    )

   }, error = function(e) {
    warning("Failed to download ", nm, ": ", e$message)
    GAlist <- log_download(
     GAlist,
     what = "1000G",
     source = "Zenodo",
     urls = doi,
     dest_path = dest,
     status = "failed",
     message = paste("Error downloading", nm, ":", e$message)
    )
   })
  }
 }



 # --------------------------------------------------------------------
 # DISEASES database (Jensen Lab)
 # --------------------------------------------------------------------
 if (what == "diseases") {
  message("Downloading DISEASES database files from JensenLab")

  dest <- GAlist$dirs["gsets"]

  urls <- c(
   "https://download.jensenlab.org/human_disease_textmining_full.tsv",
   "https://download.jensenlab.org/human_disease_textmining_filtered.tsv",
   "https://download.jensenlab.org/human_disease_knowledge_full.tsv",
   "https://download.jensenlab.org/human_disease_knowledge_filtered.tsv",
   "https://download.jensenlab.org/human_disease_experiments_full.tsv",
   "https://download.jensenlab.org/human_disease_experiments_filtered.tsv",
   "https://download.jensenlab.org/human_disease_integrated_full.tsv"
  )

  for (url in urls) {
   fname <- basename(url)
   destfile <- file.path(dest, fname)

   message(" - Downloading ", fname)

   tryCatch({
    download.file(url = url, destfile = destfile, mode = "wb")
    Sys.sleep(1)

    # Compress (if not already gzipped)
    if (!grepl("\\.gz$", destfile)) {
     R.utils::gzip(destfile, overwrite = TRUE)
    }

    GAlist <- log_download(
     GAlist,
     what = "diseases",
     source = "JensenLab DISEASES",
     urls = url,
     dest_path = dest,
     status = "success",
     message = paste(fname, "downloaded and compressed")
    )

   }, error = function(e) {
    GAlist <- log_download(
     GAlist,
     what = "diseases",
     source = "JensenLab DISEASES",
     urls = url,
     dest_path = dest,
     status = "failed",
     message = paste("Failed to download", fname, ":", e$message)
    )
   })
  }
 }

 return(GAlist)
}

# These releases and filename aliases are part of the historical layouts.
.gact_legacy_ensembl_files <- function() {
 urls <- strsplit(gact_versions[["hsa.GRCh37.0.0.1"]]$sources$ensembl, ";", fixed = TRUE)[[1L]]
 legacy <- basename(urls)
 legacy[grepl("GRCh38.*[.]gff[.]gz$", legacy)] <- "GRCh38.Regulatory_Build.regulatory_features.gff.gz"
 legacy[grepl("GRCh37.*[.]gff[.]gz$", legacy)] <- "GRCh37.Regulatory_Build.regulatory_features.gff.gz"
 data.frame(url = urls, legacy_name = legacy)
}

.gact_download_legacy_ensembl <- function(urls, directory, filenames) {
 for (i in seq_along(urls))
  utils::download.file(urls[i], file.path(directory, filenames[i]), mode = "wb")
}
