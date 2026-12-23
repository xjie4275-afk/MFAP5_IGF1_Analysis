# OPTIONAL integration test in your real R installation.
# Synthetic fixtures only: tests actual R functions in isolated temporary output.
# Rscript tests/smoke_bulk.R
pkgs<-c("sva","limma","ggplot2","DESeq2","pheatmap","glmnet","randomForest","e1071","pROC")
missing<-pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Install test packages: ",paste(missing,collapse=", "))
set.seed(2026)
tmp<-tempfile("MFAP_SMOKE_TEST_ONLY_");dir.create(tmp)
genes<-c("MFAP4","MFAP5","TWIST1","IGF1",paste0("TEST_GENE_",seq_len(396)))
samples<-sprintf("S%02d",1:24)
dataset<-rep(c("TestA","TestB"),each=12)
group<-rep(rep(c("CON","DFU"),each=6),2)
meta<-data.frame(sample=samples,dataset=dataset,group=group)
m<-matrix(rnorm(length(genes)*24,8,.5),nrow=length(genes),dimnames=list(genes,samples))
m[1:40,group=="DFU"]<-m[1:40,group=="DFU"]+2
m[,dataset=="TestB"]<-m[,dataset=="TestB"]+.5
for(b in unique(dataset))write.csv(data.frame(gene=genes,m[,dataset==b],check.names=FALSE),file.path(tmp,paste0(b,".csv")),row.names=FALSE)
write.csv(meta,file.path(tmp,"meta.csv"),row.names=FALSE)
cts<-matrix(rnbinom(length(genes)*12,mu=80,size=8),nrow=length(genes),dimnames=list(genes,samples[1:12]))
cts[1:40,7:12]<-cts[1:40,7:12]+100L
write.csv(data.frame(gene=genes,cts,check.names=FALSE),file.path(tmp,"counts.csv"),row.names=FALSE)
write.csv(data.frame(sample=samples[1:12],group=rep(c("Control","Diabetic"),each=6)),file.path(tmp,"clinical.csv"),row.names=FALSE)
q<-function(x)paste(deparse(x),collapse="")
out<-file.path(tmp,"results")
cfgfile<-file.path(tmp,"config.R")
writeLines(c(paste0("cfg$out_dir <- ",q(out)),
 paste0("cfg$bulk_files <- ",q(setNames(file.path(tmp,c("TestA.csv","TestB.csv")),c("TestA","TestB")))),
 paste0("cfg$bulk_meta <- ",q(file.path(tmp,"meta.csv"))),
 "cfg$bulk_is_log2 <- c(TestA=TRUE,TestB=TRUE)",
 paste0("cfg$clinical_counts <- ",q(file.path(tmp,"counts.csv"))),
 paste0("cfg$clinical_meta <- ",q(file.path(tmp,"clinical.csv"))),
 "cfg$run_enrichment <- FALSE","cfg$run_kegg <- FALSE"),cfgfile)
old<-Sys.getenv("MFAP_CONFIG",unset=NA_character_);Sys.setenv(MFAP_CONFIG=cfgfile)
rscript<-file.path(R.home("bin"),if(.Platform$OS.type=="windows")"Rscript.exe"else"Rscript")
run<-function(f) {
  status<-system2(rscript,c("--vanilla",shQuote(list.files(".",pattern=paste0("^",f,"$"),recursive=TRUE,full.names=TRUE))))
  if(status!=0)stop("Smoke test failed: ",f,". Test files: ",tmp)
}
run("01_bulk_integration.R")
stopifnot(file.exists(file.path(out,"01_bulk","integrated_bulk.rds")))
# ML module interface is tested with a fixed TEST-only candidate set, not a WGCNA conclusion.
dir.create(file.path(out,"02_WGCNA"),recursive=TRUE)
write.csv(data.frame(gene=genes[1:40]),file.path(out,"02_WGCNA","candidate_genes.csv"),row.names=FALSE)
run("02b_machine_learning.R")
stopifnot(file.exists(file.path(out,"02b_ML","models.rds")))
run("04_clinical_bulk.R")
stopifnot(file.exists(file.path(out,"04_clinical_bulk","clinical_bulk.rds")))
if(is.na(old))Sys.unsetenv("MFAP_CONFIG")else Sys.setenv(MFAP_CONFIG=old)
cat("PASS: actual R bulk integration, ML and DESeq2 modules ran on synthetic inputs.\n")
unlink(tmp,recursive=TRUE)
