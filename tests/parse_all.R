# Run in the repository root using Rscript tests/parse_all.R.
files <- list.files(".",pattern="\\.R$",recursive=TRUE,full.names=TRUE)
for (f in files) {
  tryCatch(parse(file=f),error=function(e) stop(f,": ",conditionMessage(e)))
  cat("OK:",f,"\n")
}
cat("Parsed",length(files),"R scripts. Syntax only, not computational validation.\n")
