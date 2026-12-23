# Execute in fresh R processes. Run from project root.
# Rscript run_pipeline.R --steps=01,02,02b --check
# Rscript run_pipeline.R --steps=05,06,07,08
args <- commandArgs(trailingOnly=TRUE)
registry <- c("05a"="05_Single_Cell_Analysis/05a_import_10x.R","01"="01_Bulk_RNAseq_Integration/01_bulk_integration.R","02"="02_WGCNA_Machine_Learning/02_WGCNA_candidates.R",
 "02b"="02_WGCNA_Machine_Learning/02b_machine_learning.R","03"="03_Longitudinal_Analysis/03_longitudinal.R","04"="04_Clinical_RNAseq/04_clinical_bulk.R",
 "05"="05_Single_Cell_Analysis/05_scRNA_preprocessing.R","06"="06_Pseudobulk_Functional_Scores/06_pseudobulk_scores.R","07"="07_Fibroblast_Milo/07_fibroblast_milo.R",
 "08"="08_CellChat/08_CellChat.R","09a"="09_pySCENIC/09a_export_fibroblast.R","10"="09_pySCENIC/10_SCENIC_analysis.R",
 "11b"="10_CellOracle/11b_perturbation_enrichment.R","12"="11_Experimental_Statistics/12_experimental_statistics.R")
if(!file.exists("config.R")) stop("Set working directory to project root first")
if("--help" %in% args || !length(args)) {
 cat("Usage: Rscript run_pipeline.R --steps=01,02,02b [--check] [--keep-going]\n")
 print(registry);quit(save="no",status=0)
}
a <- grep("^--steps=",args,value=TRUE)
if(length(a)!=1L) stop("Specify --steps=01,02,...")
steps <- strsplit(sub("^--steps=","",a),",",fixed=TRUE)[[1]]
if(any(!steps%in%names(registry))||anyDuplicated(steps)) stop("Unknown or duplicated step")
for(f in c("config.R",list.files(".",pattern="\\.R$",full.names=TRUE,recursive=TRUE))) parse(file=f)
source("config.R")
source("R/preflight.R")
check <- check_steps(steps)
write.csv(check,file.path(cfg$out_dir,"preflight.csv"),row.names=FALSE)
print(check,row.names=FALSE)
if(any(!check$ready)) quit(save="no",status=2)
if("--check" %in% args) quit(save="no",status=0)
logs <- module_dir("logs")
rscript <- file.path(R.home("bin"),if(.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
record <- list()
for(i in seq_along(steps)){
  st<-steps[i];f<-unname(registry[st])
  stamp<-format(Sys.time(),"%Y%m%d_%H%M%S")
  log<-file.path(logs,paste0(st,"_",stamp,".log"))
  cat("Running ",st,": ",f,"; log: ",log,"\n",sep="")
  tm<-Sys.time()
  status<-system2(rscript,args=c("--vanilla",shQuote(f)),stdout=log,stderr=log)
  record[[i]]<-data.frame(step=st,script=f,exit_code=status,seconds=as.numeric(difftime(Sys.time(),tm,units="secs")),log=log)
  write.csv(do.call(rbind,record),file.path(logs,"run_status.csv"),row.names=FALSE)
  if(status!=0){cat(paste(tail(readLines(log,warn=FALSE),20),collapse="\n"),"\n");if(!"--keep-going" %in% args) break}
}
quit(save="no",status=if(any(vapply(record,function(x)x$exit_code!=0,logical(1))))1L else 0L)
