# DFU longitudinal RNA-seq: MFAP4/MFAP5
# Input: counts.csv, expression.csv, Patients.xlsx in the same folder.
# This script does not treat 117 repeated samples as independent patients.
packages <- c('readxl','dplyr','tidyr','ggplot2','tibble','lme4','lmerTest','emmeans')
for (p in packages) if (!requireNamespace(p,quietly=TRUE)) stop("Install package: ", p)

base_dir <- "data/longitudinal" # path generalized for sharing
out_dir <- file.path(base_dir,'MFAP4_MFAP5_validation')
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)

# --- clinical metadata ---
clinical <- readxl::read_excel(file.path(base_dir,'Patients.xlsx'))
names(clinical) <- tolower(trimws(names(clinical)))
stopifnot(all(c('sample','week','patient','healed') %in% names(clinical)))
clinical <- clinical |>
  dplyr::mutate(sample=trimws(as.character(sample)),patient=trimws(as.character(patient)),
                week_num=as.numeric(gsub('[^0-9.]','',as.character(week))),
                healed=dplyr::case_when(tolower(trimws(as.character(healed))) %in% c('yes','y','1','healed') ~ 'Healer',
                                          tolower(trimws(as.character(healed))) %in% c('no','n','0','non-healer') ~ 'Non-Healer',
                                          TRUE ~ NA_character_),
                healed=factor(healed,levels=c('Non-Healer','Healer')))
stopifnot(!anyNA(clinical$week_num),!anyNA(clinical$healed),!anyDuplicated(clinical$sample),
          all(dplyr::count(clinical,patient)$n > 0))
print(clinical |> dplyr::count(healed,patient))

# --- flexible matrix reader: genes in rows OR samples in rows ---
read_gene_matrix <- function(path, sample_ids) {
  x <- utils::read.csv(path,check.names=FALSE,stringsAsFactors=FALSE)
  if (ncol(x)<2) stop('Matrix has fewer than 2 columns: ',path)
  # locate sample columns, allowing .csv import artifacts and D prefixes
  normalize_id <- function(z) sub('\\.csv$','',sub('^X(?=D[0-9]+$)','',trimws(z),perl=TRUE))
  col_ids <- normalize_id(names(x))
  col_hits <- sum(col_ids %in% sample_ids)
  first_ids <- normalize_id(as.character(x[[1]]))
  row_hits <- sum(first_ids %in% sample_ids)
  if (col_hits >= 10 && col_hits >= row_hits) {
    sample_cols <- which(col_ids %in% sample_ids)
    annotation <- x[,setdiff(seq_len(ncol(x)),sample_cols),drop=FALSE]
    gene_candidates <- grep('gene.?name|gene.?symbol|symbol|^gene$|hgnc',names(annotation),ignore.case=TRUE)
    gene_col <- if(length(gene_candidates)) gene_candidates[1] else 1
    genes <- trimws(as.character(annotation[[gene_col]]))
    m <- as.matrix(x[,sample_cols,drop=FALSE]); storage.mode(m) <- 'numeric'
    rownames(m) <- genes; colnames(m) <- col_ids[sample_cols]
  } else if(row_hits >= 10) {
    gene_cols <- grep('^MFAP4$|^MFAP5$',names(x),ignore.case=TRUE)
    if(length(gene_cols)<2) stop('Samples appear in rows, but gene symbols are not column names. Inspect colnames().')
    m <- t(as.matrix(x[,setdiff(seq_len(ncol(x)),1),drop=FALSE]));storage.mode(m)<-'numeric'
    rownames(m) <- names(x)[-1];colnames(m)<-first_ids
  } else stop('Could not identify >=10 matching sample IDs in ',basename(path),'. Inspect names and first rows.')
  if(anyDuplicated(colnames(m))) stop('Duplicate sample IDs in ',path)
  if(anyDuplicated(rownames(m))) {
    message('Duplicated gene symbols; keeping first occurrence (inspect gene annotation).')
    m <- m[!duplicated(rownames(m)),,drop=FALSE]
  }
  m
}

expr <- read_gene_matrix(file.path(base_dir,'expression.csv'),clinical$sample)
counts <- read_gene_matrix(file.path(base_dir,'counts.csv'),clinical$sample)
cat('expression dimensions:',dim(expr),'\ncounts dimensions:',dim(counts),'\n')
print(data.frame(Gene=c('MFAP4','MFAP5'),
                 In_expression=c('MFAP4','MFAP5') %in% rownames(expr),
                 In_counts=c('MFAP4','MFAP5') %in% rownames(counts)))
stopifnot(all(c('MFAP4','MFAP5') %in% rownames(expr)))
matched <- intersect(colnames(expr),clinical$sample)
if(length(matched)<100) warning('Only ',length(matched),' samples matched; verify input headers.')
meta <- clinical[match(matched,clinical$sample),,drop=FALSE]
stopifnot(identical(meta$sample,matched))

# IMPORTANT: inspect expression.csv's README to establish units/log transformation.
# Set expression_is_log2 = TRUE if already log2-transformed.
# For raw nonnegative normalized expression (e.g., TPM), use FALSE.
expression_is_log2 <- FALSE
if(any(!is.finite(expr[c('MFAP4','MFAP5'),matched]))) stop('Nonfinite target expression values.')
if(!expression_is_log2 && any(expr[c('MFAP4','MFAP5'),matched]<0))
  stop('Negative values: expression likely already transformed. Set expression_is_log2=TRUE after checking README.')

target <- as.data.frame(t(expr[c('MFAP4','MFAP5'),matched,drop=FALSE])) |>
  tibble::rownames_to_column('sample') |>
  tidyr::pivot_longer(c('MFAP4','MFAP5'),names_to='Gene',values_to='original_expression') |>
  dplyr::left_join(meta,by='sample') |>
  dplyr::mutate(log_expression=if(expression_is_log2) original_expression else log2(original_expression+1))
write.csv(target,file.path(out_dir,'01_MFAP4_MFAP5_sample_expression.csv'),row.names=FALSE)
write.csv(meta,file.path(out_dir,'00_patient_sample_mapping.csv'),row.names=FALSE)

# Figure 1: earliest shared time point, week 1, independent patients
w1 <- dplyr::filter(target,week_num==1)
p1 <- ggplot2::ggplot(w1,ggplot2::aes(healed,log_expression,color=healed))+
  ggplot2::geom_point(size=2.8,position=ggplot2::position_jitter(width=.07,height=0,seed=11))+
  ggplot2::facet_wrap(~Gene,scales='free_y')+
  ggplot2::scale_color_manual(values=c('Non-Healer'='#7968A7','Healer'='#D87883'))+
  ggplot2::labs(x=NULL,y='log2(expression + 1)',title='Week 1: patient-level comparison')+
  ggplot2::theme_classic(base_size=13)+ggplot2::theme(legend.position='none')
ggplot2::ggsave(file.path(out_dir,'Fig1_week1_patient_comparison.pdf'),p1,width=7,height=4.5)

# Descriptive effect sizes, exploratory Wilcoxon (small n)
w1_stats <- dplyr::bind_rows(lapply(split(w1,w1$Gene),function(z) {
  a <- z$log_expression[z$healed=='Healer'];b <- z$log_expression[z$healed=='Non-Healer']
  data.frame(Gene=as.character(z$Gene[1]),n_Healer=length(a),n_NonHealer=length(b),
             median_Healer=median(a),median_NonHealer=median(b),
             delta_median=median(a)-median(b),
             exploratory_p=if(length(a)>=2 && length(b)>=2) stats::wilcox.test(a,b,exact=FALSE)$p.value else NA_real_)
}))
write.csv(w1_stats,file.path(out_dir,'02_week1_exploratory_comparison.csv'),row.names=FALSE)
print(w1_stats)

# Figure 2: each patient's longitudinal trajectory (not group mean alone)
p2 <- ggplot2::ggplot(target,ggplot2::aes(week_num,log_expression,group=patient,color=healed))+
  ggplot2::geom_line(alpha=.5,linewidth=.55)+ggplot2::geom_point(size=1.5,alpha=.8)+
  ggplot2::facet_wrap(~Gene,scales='free_y')+
  ggplot2::scale_color_manual(values=c('Non-Healer'='#7968A7','Healer'='#D87883'))+
  ggplot2::labs(x='Week',y='log2(expression + 1)',color=NULL)+
  ggplot2::theme_classic(base_size=13)+ggplot2::theme(legend.position='top')
ggplot2::ggsave(file.path(out_dir,'Fig2_patient_trajectories.pdf'),p2,width=10,height=5)

# Figure 3: equal-weight patient summaries within week, show observed weeks only
week_patient <- target |> dplyr::group_by(Gene,healed,patient,week_num) |>
  dplyr::summarise(log_expression=median(log_expression),.groups='drop')
week_summary <- week_patient |> dplyr::group_by(Gene,healed,week_num) |>
  dplyr::summarise(n_patients=dplyr::n_distinct(patient),median=median(log_expression),
                   q25=stats::quantile(log_expression,.25),q75=stats::quantile(log_expression,.75),.groups='drop')
write.csv(week_summary,file.path(out_dir,'03_weekly_patient_summary.csv'),row.names=FALSE)
p3 <- ggplot2::ggplot(dplyr::filter(week_summary,n_patients>=2),
                      ggplot2::aes(week_num,median,color=healed,group=healed))+
  ggplot2::geom_line(linewidth=.85)+ggplot2::geom_point(ggplot2::aes(size=n_patients))+
  ggplot2::facet_wrap(~Gene,scales='free_y')+
  ggplot2::scale_color_manual(values=c('Non-Healer'='#7968A7','Healer'='#D87883'))+
  ggplot2::labs(x='Week',y='Median log2(expression + 1)',color=NULL,size='Patients')+
  ggplot2::theme_classic(base_size=13)+ggplot2::theme(legend.position='top')
ggplot2::ggsave(file.path(out_dir,'Fig3_weekly_patient_medians.pdf'),p3,width=9,height=5)

# Linear mixed-effects exploratory analysis; time modeled continuously.
# Inspect trajectories; for nonlinear time trends consider splines / restricted early window.
model_results <- list()
for(g in c('MFAP4','MFAP5')) {
  dat <- dplyr::filter(target,Gene==g)
  fit <- lmerTest::lmer(log_expression ~ healed * week_num + (1|patient),data=dat,REML=FALSE)
  tab <- as.data.frame(summary(fit)$coefficients)
  tab$Term <- rownames(tab);tab$Gene <- g
  model_results[[g]] <- tab
  saveRDS(fit,file.path(out_dir,paste0('LMM_',g,'.rds')))
  cat('\n',g,'\n');print(summary(fit))
}
write.csv(dplyr::bind_rows(model_results),file.path(out_dir,'04_mixed_model_coefficients.csv'),row.names=FALSE)
cat('\nCompleted. Check all output files in: ',out_dir,'\n')
