# Run from project root: Rscript tests/smoke_test.R
# No study data are used. All test outputs are written to a temporary directory.
source("config.R")
tmp <- tempfile("MFAP_TEST_ONLY_");dir.create(tmp)
expect_error <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
mfile <- file.path(tmp,"counts.csv")
write.csv(data.frame(gene=c("MFAP4","MFAP5"),"001"=c(5L,8L),"002"=c(2L,6L),check.names=FALSE),mfile,row.names=FALSE)
m <- read_matrix(mfile,TRUE)
stopifnot(identical(colnames(m),c("001","002")),identical(rownames(m),c("MFAP4","MFAP5")),is.integer(m))
mmeta <- file.path(tmp,"metadata.csv")
write.csv(data.frame(sample=c("002","001"),group=c("B","A")),mmeta,row.names=FALSE)
meta <- match_meta(m,read_table(mmeta,c("sample","group")))
stopifnot(identical(meta$sample,c("001","002")),identical(meta$group,c("A","B")))
expect_error(match_meta(m,meta[1,,drop=FALSE]))
expect_error(valid_counts(matrix(c(1,-1),nrow=1)))
expect_error(valid_counts(matrix(c(1,1.5),nrow=1)))
expect_error(group_factor(c("A","B"),c("A","B"),2L))
stopifnot(is.null(finite_cor(1:3,c(1,1,1))))
stopifnot(abs(unname(finite_cor(1:4,2:5)$estimate)-1)<1e-8)
cat("PASS: base R input contract and correlation checks\n")
if(all(vapply(c("ggplot2","dplyr"),requireNamespace,logical(1),quietly=TRUE))){
  stats <- data.frame(panel="TEST_ONLY",endpoint=rep(c("unpaired","paired"),each=8),
    replicate=c(sprintf("U%02d",1:8),rep(sprintf("P%02d",1:4),2)),
    group=rep(rep(c("A","B"),each=4),2),time=NA,
    value=c(1,3,4,5,5,7,8,10,1,3,4,5,3,6,6,9),
    analysis=rep(c("welch","paired_t"),each=8))
  statsfile <- file.path(tmp,"stats.csv");write.csv(stats,statsfile,row.names=FALSE)
  cfgfile <- file.path(tmp,"config_test.R")
  writeLines(c(paste0("cfg$out_dir <- ",deparse(file.path(tmp,"results"))),
               paste0("cfg$stats_data <- ",deparse(statsfile))),cfgfile)
  rscript <- file.path(R.home("bin"),if(.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  orig <- Sys.getenv("MFAP_CONFIG",unset=NA_character_)
  Sys.setenv(MFAP_CONFIG=cfgfile)
  status <- system2(rscript,c("--vanilla",shQuote("11_Experimental_Statistics/12_experimental_statistics.R")))
  if(is.na(orig)) Sys.unsetenv("MFAP_CONFIG") else Sys.setenv(MFAP_CONFIG=orig)
  stopifnot(status==0,all(file.exists(file.path(tmp,"results","12_experiments",c("TEST_ONLY__unpaired_test.csv","TEST_ONLY__paired_test.csv")))))
  cat("PASS: experimental statistics scripts executed on synthetic fixtures\n")
} else cat("SKIP: stats test (ggplot2/dplyr missing)\n")
unlink(tmp,recursive=TRUE)
cat("Smoke test finished. No research output generated.\n")
