# -----------------------------------------------------------------------------
# Regenerate selected quantitative panels from previously computed source data.
# Run from repository root: Rscript figures/plot_core_panels.R
# No re-fitting, synthetic observations or manual AUC/R/P-value entry.
# The original analyses save the source CSVs. Missing panels are logged.
# -----------------------------------------------------------------------------
source("config.R")
need("ggplot2")
library(ggplot2)
out <- module_dir("figure_panels")
palette <- c(CON="#547D9C",DFU="#C66A69",Control="#547D9C",
             Diabetic="#C66A69",DFU_H="#547D9C",DFU_nH="#C66A69")
theme_pub <- theme_classic(base_size=11)+
  theme(axis.text=element_text(color="#222222"),
        axis.line=element_line(linewidth=.4),
        legend.title=element_blank())
status <- list()

# Read the real output table; register missing files instead of generating examples.
panel <- function(id,path,required,draw,width=5,height=4) {
  p <- file.path(cfg$out_dir,path)
  if (!file.exists(p)) {
    status[[id]] <<- data.frame(panel=id,status="missing input",source=path)
    return(invisible(NULL))
  }
  err <- ""
  d <- tryCatch(read_table(p,required),error=function(e){err <<- conditionMessage(e);NULL})
  plot <- if (!is.null(d)) tryCatch(draw(d),error=function(e){err <<- conditionMessage(e);NULL}) else NULL
  if (is.null(plot)) {
    status[[id]] <<- data.frame(panel=id,status=paste("not generated:",err),source=path)
    return(invisible(NULL))
  }
  ggsave(file.path(out,paste0(id,".pdf")),plot,width=width,height=height,bg="white")
  write.csv(d,file.path(out,paste0(id,"_source_data.csv")),row.names=FALSE)
  status[[id]] <<- data.frame(panel=id,status="created",source=path)
}

# Fig1: MFAP4/MFAP5 correlation on the discovery samples.
panel("Fig1_MFAP_expression_correlation",
      "02b_ML/MFAP_expression.csv",c("MFAP4","MFAP5"),function(d) {
  ggplot(d,aes(MFAP4,MFAP5))+
    geom_point(color="#456E86",size=2)+geom_smooth(method="lm",color="#333333")+
    labs(x="MFAP4 expression",y="MFAP5 expression")+theme_pub
})

# Fig4: fibroblast MFAP index vs IGF1; each point is an independent donor.
panel("Fig4_MFAP_IGF1","06_pseudobulk/MFAP_IGF1_index.csv",
      c("donor","group","MFAP_index","IGF1"),function(d) {
  ggplot(d,aes(MFAP_index,IGF1,color=group))+
    geom_point(size=2.5)+geom_smooth(aes(group=1),method="lm",color="grey35")+
    scale_color_manual(values=palette)+
    labs(x="MFAP index",y="IGF1 (log2 normalized pseudobulk count + 1)")+
    theme_pub
})

# Fig4: donor-level activation and cell-cycle program scores.
for (metric in c("keratinocyte_activation","cell_cycle","reepithelialization")) {
  panel(paste0("Fig4_basal_",metric),"06_pseudobulk/basal_donor_scores.csv",
        c("donor","group"),function(d) {
    if (!metric %in% names(d)) stop("Missing verified score: ",metric)
    ggplot(d,aes(group,.data[[metric]],color=group))+
      geom_boxplot(width=.5,outlier.shape=NA)+geom_jitter(width=.075,size=2)+
      scale_color_manual(values=palette)+labs(x=NULL,y=metric)+theme_pub
  })
}

# Fig4/5: CellChat IGF probability vs basal reepithelialization score.
panel("Fig4_IGF_reepithelialization","08_CellChat/Fig5A_source_data.csv",
      c("donor","group","IGF","reepithelialization"),function(d) {
  ggplot(d,aes(IGF,reepithelialization,color=group))+
    geom_point(size=2.5)+geom_smooth(aes(group=1),method="lm",color="grey35")+
    scale_color_manual(values=palette)+labs(x="IGF communication probability",
      y="Reepithelialization score")+theme_pub
})

# Fig6: c01 regulon activity. Compare donors, not individual cells.
panel("Fig6_TWIST1_c01","10_regulon/donor_regulon_AUC.csv",
      c("donor","group","fib_cluster","TWIST1_AUC"),function(d) {
  d <- d[d$fib_cluster==cfg$c01_label & d$group %in% cfg$healing_groups,]
  if(!nrow(d)) stop("No c01 donor data in selected healing groups")
  ggplot(d,aes(group,TWIST1_AUC,color=group))+
    geom_boxplot(width=.5,outlier.shape=NA)+geom_jitter(width=.075,size=2)+
    scale_color_manual(values=palette)+labs(x=NULL,y="TWIST1 regulon AUC")+
    theme_pub
})
panel("Fig6_TWIST1_MFAP","10_regulon/Fig6M_source_data.csv",
      c("donor","group","TWIST1_AUC","MFAP_index"),function(d) {
  ggplot(d,aes(TWIST1_AUC,MFAP_index,color=group))+
    geom_point(size=2.5)+geom_smooth(aes(group=1),method="lm",color="grey35")+
    scale_color_manual(values=palette)+labs(x="TWIST1 regulon AUC",y="MFAP index")+
    theme_pub
})
write.csv(do.call(rbind,status),file.path(out,"panel_status.csv"),row.names=FALSE)
record_session(out)
