#' Summarize a research release or process legacy GSEA and BLR results
#'
#' @param GAlist A list containing directory paths and potentially other information
#' @return For a linked research release, a one-row inventory summary.
#'   Legacy databases retain their result processing behavior.
#' @export

summaryDB <- function(GAlist = NULL) {
 if (!is.null(GAlist$research)) {
  x <- inventoryDB(GAlist, counts = FALSE)
  return(data.frame(version = GAlist$version, markers = length(GAlist$rsids),
                    studies = nrow(x$studies), columns = sum(x$studies$matrix),
                    banks = nrow(x$banks), annotations = length(GAlist$annotations)))
 }
 if (is.null(GAlist)) {
  stop("GAlist is required.")
 }

 processGSEA(GAlist)
 processBLR(GAlist)
}

processGSEA <- function(GAlist) {
 message("Processing GSEA result")

 # Read GSEA results and remove NAs
 resEUR <- readRDS(file.path(GAlist$dirs["gsea"], "res_vegas_eur_filtered.rds"))
 resEAS <- na.omit(readRDS(file.path(GAlist$dirs["gsea"], "res_vegas_eas_filtered.rds")))
 resSAS <- na.omit(readRDS(file.path(GAlist$dirs["gsea"], "res_vegas_sas_filtered.rds")))

 # Determine common genes
 genes <- Reduce(intersect, list(rownames(resEUR$Z), rownames(resEAS), rownames(resSAS)))

 # Combine and save results
 saveCombinedResults(resEUR, resEAS, resSAS, genes, GAlist$dirs["gsea"])
}

processBLR <- function(GAlist) {
 message("Processing BLR result")

 # Process each study
 studyIDs <- getStudyIDs(GAlist$dirs["gbayes"])
 gbayesfiles <- list.files(GAlist$dirs["gbayes"], pattern = ".rds", full.names = TRUE)
 processStudies(gbayesfiles, studyIDs, GAlist$dirs["gbayes"])
}

getStudyIDs <- function(dirPath) {
 studyIDs <- list.files(dirPath, pattern = ".rds")
 studyIDs <- gsub("fit_blr_pruned_|.rds", "", studyIDs)
 return(studyIDs)
}

processStudies <- function(gbayesfiles, studyIDs, dirPath) {
 # Iterate over studies and save results
 for (i in seq_along(gbayesfiles)) {
  fit <- readRDS(gbayesfiles[i])
  saveStudyResults(fit, studyIDs[i], dirPath)
 }
}

saveCombinedResults <- function(resEUR, resEAS, resSAS, genes, dirPath) {
 # Combining Z and P values
 Z <- cbind(resEUR$Z[genes,], GWAS7 = resEAS[genes, "Z"], GWAS8 = resSAS[genes, "Z"])
 P <- cbind(resEUR$p[genes,], GWAS7 = resEAS[genes, "p"], GWAS8 = resSAS[genes, "p"])

 # Save the combined results
 saveRDS(Z, file = file.path(dirPath, "Z_vegas_filtered.rds"))
 saveRDS(P, file = file.path(dirPath, "P_vegas_filtered.rds"))

 # Additional processing and saving data if required...
}

saveStudyResults <- function(fit, studyID, dirPath) {
 # Saving different statistical results
 fnstat <- file.path(dirPath, paste0(studyID, "_stat_BayesC.txt.gz"))
 fwrite(fit$stat[!fit$stat$bm == 0,], file = fnstat)

 fnpost <- file.path(dirPath, paste0(studyID, "_post_BayesC.txt.gz"))
 fwrite(cbind(fit$post, fit$conv[, -4]), file = fnpost)

}



# https://www.medrxiv.org/content/10.1101/2020.09.08.20190561v1
# Promoter capture Hi-C
# Enhancer-promoter correlation
# ABC-Max


# if(what=="pharmgkb") {
#  cwd <- getwd()
#  setwd(GAlist$dirs["drugdb"])
#  url <- "https://api.pharmgkb.org/v1/download/file/data/drugLabels.zip"
#  output_file <-  file.path(GAlist$dirs["drugdb"],"drugLabels.zip")
#  download.file(url, destfile = output_file, mode = "wb")
#  unzip(output_file)
#  file.remove(output_file)
#  url <- "https://api.pharmgkb.org/v1/download/file/data/relationships.zip"
#  output_file <-  file.path(GAlist$dirs["drugdb"],"relationships.zip")
#  download.file(url, destfile = output_file, mode = "wb")
#  unzip(output_file)
#  file.remove(output_file)
#  url <- "https://api.pharmgkb.org/v1/download/file/data/clinicalVariants.zip"
#  output_file <-  file.path(GAlist$dirs["drugdb"],"clinicalVariants.zip")
#  download.file(url, destfile = output_file, mode = "wb")
#  unzip(output_file)
#  file.remove(output_file)
#  url <- "https://api.pharmgkb.org/v1/download/file/data/automated_annotations.zip"
#  output_file <-  file.path(GAlist$dirs["drugdb"],"automated_annotations.zip")
#  download.file(url, destfile = output_file, mode = "wb")
#  unzip(output_file)
#  file.remove(output_file)
#  setwd(cwd)
# }

# if(what=="opentargets") {
#  dir.create(file.path(GAlist$dirs["drugdb"], "targets"))
#  dir.create(file.path(GAlist$dirs["drugdb"], "diseases"))
#  dir.create(file.path(GAlist$dirs["drugdb"], "diseaseToPhenotype"))
#  dir.create(file.path(GAlist$dirs["drugdb"], "significantAdverseDrugReactions"))
#  dir.create(file.path(GAlist$dirs["drugdb"], "associationByDatasourceDirect"))
#  dir.create(file.path(GAlist$dirs["drugdb"], "associationByDatatypeDirect"))
#  dir.create(file.path(GAlist$dirs["drugdb"], "associationByOverallDirect"))
#
#  # Download opentarget
#  urls <- c("ftp.ebi.ac.uk/pub/databases/opentargets/platform/22.11/output/etl/json/targets/",
#            "ftp.ebi.ac.uk/pub/databases/opentargets/platform/22.11/output/etl/json/diseases/",
#            "ftp.ebi.ac.uk/pub/databases/opentargets/platform/22.11/output/etl/json/diseaseToPhenotype/",
#            "ftp.ebi.ac.uk/pub/databases/opentargets/platform/22.11/output/etl/json/fda/significantAdverseDrugReactions/",
#            "ftp.ebi.ac.uk/pub/databases/opentargets/platform/22.11/output/etl/json/associationByDatasourceDirect/",
#            "ftp.ebi.ac.uk/pub/databases/opentargets/platform/22.11/output/etl/json/associationByDatatypeDirect/",
#            "ftp.ebi.ac.uk/pub/databases/opentargets/platform/22.11/output/etl/json/associationByOverallDirect/")
#
#  for (i in 1:length(urls)) {
#   urldir <- unlist(strsplit(urls[i],split="/"))
#   urldir <- urldir[length(urldir)]
#   files = getURL(urls[i], ftp.use.epsv = FALSE, dirlistonly = TRUE)
#   files <- stringr::str_c(urls[i], stringr::str_split(files, "\n")[[1]])
#   files <- stringr::str_trim(files)
#   is.json <- grep(".json",files, fixed=TRUE)
#   files <- files[is.json]
#   for (j in 1:length(files)) {
#    destfile <- unlist(strsplit(files[j],split="/"))
#    destfile <- destfile[length(destfile)]
#    destfile <- file.path(file.path(GAlist$dirs["drugdb"], urldir),destfile)
#    download.file(url=files[j], mode = "wb", dest=destfile)
#   }
#  }
#  files <- dir(file.path(GAlist$dirs["drugdb"], "associationByOverallDirect"), full.names = TRUE)
#  df <- NULL
#  for (i in 1:length(files)) {
#   con <- file(files[i],"r")
#   df <- rbind(df,jsonlite::stream_in(con))
#   close(con)
#  }
#  filename <- file.path(GAlist$dirs["drugdb"], "associationByOverallDirect.tsv")
#  fwrite(df, file=filename)
#
#  files <- dir(file.path(GAlist$dirs["drugdb"], "associationByDatatypeDirect"), full.names = TRUE)
#  df <- NULL
#  for (i in 1:length(files)) {
#   con <- file(files[i],"r")
#   df <- rbind(df,jsonlite::stream_in(con))
#   close(con)
#  }
#  filename <- file.path(GAlist$dirs["drugdb"], "associationByDatatypeDirect.tsv")
#  fwrite(df, file=filename)
#
#  files <- dir(file.path(GAlist$dirs["drugdb"], "associationByDatasourceDirect"), full.names = TRUE)
#  df <- NULL
#  for (i in 1:length(files)) {
#   con <- file(files[i],"r")
#   df <- rbind(df,jsonlite::stream_in(con))
#   close(con)
#  }
#  filename <- file.path(GAlist$dirs["drugdb"], "associationByDatasourceDirect.tsv")
#  fwrite(df, file=filename)
# }

# if(what=="alphamissense") {
#  url <- "https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg19.tsv.gz"
#  destfile <- file.path(GAlist$dirs["gsets"],gsub("https://storage.googleapis.com/dm_alphamissense/","",url))
#  download.file(url=url, mode = "wb", dest=destfile)
#  url <- "https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz"
#  destfile <- file.path(GAlist$dirs["gsets"],gsub("https://storage.googleapis.com/dm_alphamissense/","",url))
#  download.file(url=url, mode = "wb", dest=destfile)
# }

#
# drug2eg <- split( drugdb$entrez_id, f=as.factor(drugdb$drug_name) )
# drug2eg <- lapply(drug2eg,function(x){as.character(x)})
# drug2eg <- drug2eg[!names(drug2eg)==""]
#
# drug2ensg <- lapply(drug2eg,function(x){na.omit(unlist(GAlist$map$eg2ensg[x]))})
# drug2ensg <- lapply(drug2ensg, function(x){unique(x)})
# drug2ensg <- drug2ensg[sapply(drug2ensg, function(x){ !any(is.na(x)) } )]
# drug2ensg <- drug2ensg[ sapply(drug2ensg, length)>0]
#
# #saveRDS(drug2ensg,file=file.path(GAlist$dirs["gsets"],"drug2ensg.rds"))
# saveRDS(drug2ensg,file=file.path(GAlist$dirs["gsets"],"drugGenes.rds"))
#

#' @export
#'
#' @title Write feature statistics to a CSV file
#'
#' @description Retrieves feature statistics and writes a semicolon-separated CSV, optionally including spreadsheet hyperlinks.
#'
#' @param GAlist GACT database list containing directory paths, study metadata and mappings.
#' @param feature Feature type accepted by getFeatureStat().
#' @param featureID Optional feature IDs forwarded to getFeatureStat().
#' @param studyID Optional study IDs forwarded to getFeatureStat().
#' @param threshold Threshold forwarded to getFeatureStat(); its use depends on that retrieval route.
#' @param format Retrieval format forwarded to getFeatureStat(); the export code expects tabular output.
#' @param file.csv Destination CSV path passed to write.csv2().
#' @param hyperlink Include spreadsheet hyperlink formulas in feature identifiers.
#'
#' @return The return value of write.csv2(), invisibly; the CSV file is written as a side effect.
#' @export
writeStatDB <- function(GAlist=NULL, feature=NULL, featureID=NULL,
                      studyID=NULL, threshold=0.95,
                      format="data.frame", file.csv=NULL, hyperlink=TRUE) {
 res <- getFeatureStat(GAlist=GAlist, feature=feature, featureID=featureID,
                 studyID=studyID, threshold=threshold,
                 format=format)
 features <- c("Markers","Genes","Proteins","GO","Pathways",
               "ProteinComplexes","ChemicalComplexes","Chromosomes")
 if(!feature%in%features) stop(paste("feature:",feature,"not in database"))
 header <- c("Marker ID","Gene ID","Protein ID","GO ID","Pathway ID",
             "Protein ID","Chemical ID", "Chromosome ID")
 names(header) <- features
 if(feature=="Genes") {
  if(hyperlink) {
   res <- cbind(rownames(res), res)
   res2hyperlink_ensembl <- paste0("http://www.ensembl.org/Homo_sapiens/Gene/Summary?g=",res[,1])
   res2hyperlink_opentarget <- paste0("https://platform.opentargets.org/target/",res[,1])
   colnames(res)[1:3] <- c("Ensembl Gene ID","Open Target","Symbol")

   res2hyperlink_ensembl <- paste0("=Hyperlink(",'"',res2hyperlink_ensembl,'"',";",'"',res[,1],'"',")")
   res2hyperlink_opentarget <- paste0("=Hyperlink(",'"',res2hyperlink_opentarget,'"',";",'"',res[,1],'"',")")
   res[,1] <- res2hyperlink_ensembl
   res[,2] <- res2hyperlink_opentarget
  }
 }
 res2html <- c("https://www.ncbi.nlm.nih.gov/snp/",
               "http://www.ensembl.org/Homo_sapiens/Gene/Summary?g=",
               "http://www.ensembl.org/Homo_sapiens/Protein/Summary?p=",
               "https://www.ebi.ac.uk/QuickGO/term/",
               "https://reactome.org/content/detail/",
               "https://string-db.org/network/9606.",
               "https://pubchem.ncbi.nlm.nih.gov/compound/")

 names(res2html) <- c("Marker","Genes","Proteins","GO","Pathways",
                      "ProteinComplexes","ChemicalComplexes")

 if(!feature=="Genes") {
  res2hyperlink <- paste0(res2html[feature],res[,1])
  if(feature=="ChemicalComplexes") res2hyperlink <- paste0(res2html[feature],substring(res[,1],5,nchar(as.character(res[,1]))))
  res2hyperlink <- paste0("=Hyperlink(",'"',res2hyperlink,'"',";",'"',res[,1],'"',")")
  if(hyperlink) res[,1] <- res2hyperlink
  colnames(res)[1] <- header[feature]
 }

 write.csv2(res,file=file.csv,row.names=FALSE)
}

#' Read saved feature statistics
#'
#' @param GAlist gact database descriptor with registered results files.
#' @param feature Feature type, such as `"Markers"`, `"Genes"` or `"Pathways"`.
#' @param featureID,studyID,trait,threshold Retained compatibility arguments.
#'   This legacy reader returns the selected stored statistic columns.
#' @param format `"data.frame"` (default) or `"list"`. Marker results are
#'   returned as a data frame.
#' @param hyperlink Include spreadsheet hyperlinks in tabular feature IDs.
#' @param cls Saved statistic column names after the `z_` prefix is converted
#'   to `p=`. The default is `"p=0.01"`.
#' @return Stored statistics as a data frame or list.
#' @seealso [getGWAS()] for study-level marker results and [getVEGAS()] for
#'   study-level gene scores.
#' @export
getFeatureStat <- function(GAlist=NULL, feature=NULL, featureID=NULL,
                    studyID=NULL, trait="t2d", threshold=1,
                    format="data.frame", hyperlink=FALSE, cls=NULL) {

 features <- c("Markers","Genes","Proteins","GO","Pathways",
               "ProteinComplexes","ChemicalComplexes")
 header <- c("Marker ID","Gene ID","Protein ID","GO ID","Pathway ID",
             "Protein ID","Chemical ID")
 names(header) <- features

 if(feature=="Markers") {
  res <- readRDS(GAlist$gstatfiles)
  res <- as.data.frame(res)
  rownames(res) <- res$rsids
  return(res)
 }

 if(!feature%in%GAlist$features) stop(paste("feature:",feature,"not in GACT database"))

 res <- readRDS(GAlist$gseafiles[feature])
 #cls <- c("z_0.001","z_0.05","z_0.95")
 if(!is.null(cls)) {
  #add check
 }
 if(is.null(cls)) cls <- c("p=0.01")
 colnames(res$stat) <- gsub("z_","p=",colnames(res$stat))
 colnames(res$p) <- gsub("z_","p=",colnames(res$p))
 res$p[res$stat==0] <- 1
 res$stat <- res$stat[,cls]
 res$p <- res$p[,cls]

 if(format=="data.frame") {
  res <- as.data.frame(res)

  if(feature=="Genes") {
   if(!hyperlink) {
    res <- cbind(rownames(res),GAlist$map[["ensg2sym"]][rownames(res)], res)
    colnames(res)[1:2] <- c("Ensembl Gene ID","Symbol")
   }
   if(hyperlink) {
    res <- cbind(rownames(res),rownames(res),GAlist$map[["ensg2sym"]][rownames(res)], res)
    res2hyperlink_ensembl <- paste0("http://www.ensembl.org/Homo_sapiens/Gene/Summary?g=",res[,1])
    res2hyperlink_opentarget <- paste0("https://platform.opentargets.org/target/",res[,1])
    colnames(res)[1:3] <- c("Ensembl Gene ID","Open Target","Symbol")

    res2hyperlink_ensembl <- paste0("=Hyperlink(",'"',res2hyperlink_ensembl,'"',";",'"',res[,1],'"',")")
    res2hyperlink_opentarget <- paste0("=Hyperlink(",'"',res2hyperlink_opentarget,'"',";",'"',res[,1],'"',")")
    res[,1] <- res2hyperlink_ensembl
    res[,2] <- res2hyperlink_opentarget
   }
  }

  res2html <- c("https://www.ncbi.nlm.nih.gov/snp/",
                "http://www.ensembl.org/Homo_sapiens/Gene/Summary?g=",
                "http://www.ensembl.org/Homo_sapiens/Protein/Summary?p=",
                "https://www.ebi.ac.uk/QuickGO/term/",
                "https://reactome.org/content/detail/",
                "https://string-db.org/network/9606.",
                "https://pubchem.ncbi.nlm.nih.gov/compound/")

  names(res2html) <- c("Marker","Genes","Proteins","GO","Pathways",
                       "ProteinComplexes","ChemicalComplexes")



  if(!feature=="Genes") {
   res <- cbind(rownames(res), res)
   res2hyperlink <- paste0(res2html[feature],res[,1])
   if(feature=="ChemicalComplexes") res2hyperlink <- paste0(res2html[feature],substring(res[,1],5,nchar(as.character(res[,1]))))
   res2hyperlink <- paste0("=Hyperlink(",'"',res2hyperlink,'"',";",'"',res[,1],'"',")")
   if(hyperlink) res[,1] <- res2hyperlink
   colnames(res)[1] <- header[feature]
  }
 }

 return(res)
}
