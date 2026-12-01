# Comparative liver and urinary EV proteomics
# Analysis workflow for the ND, HFDE, HFDM and HFDL rat cohorts.
# Run from the repository root: source("scripts/proteomics_analysis.R")
# Input tables are read from the local data/ directory.

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Install the ggplot2 package: install.packages('ggplot2')", call. = FALSE)
}

CONFIG <- list(
  mode = "already_median_normalized_log2",
  groups = c("ND", "HFDE", "HFDM", "HFDL"),
  stages = c("HFDE", "HFDM", "HFDL"),
  samples = unlist(lapply(c("ND", "HFDE", "HFDM", "HFDL"),
                          function(g) paste0(g, "-", seq_len(3)))),
  compartments = c("Liver", "Urinary EVs"),
  min_observations_per_group = 2L,
  dep_nominal_p = 0.05,
  dep_min_abs_log2fc = 1.0,
  ipa_nominal_p = 0.05,
  ipa_min_abs_log2fc = 0.5,
  rf_trees = 2000L,
  rf_mtry = 2L,
  rf_seed = 20261116L
)

# Data handling and statistical utilities
assert_true <- function(condition, explanation) {
  if (!isTRUE(condition)) stop(explanation, call. = FALSE)
}
required_cols <- function(x, cols, label="table") {
  missing <- setdiff(cols, colnames(x))
  assert_true(length(missing)==0, paste(label, "missing columns:", paste(missing, collapse=", ")))
}
ensure_out <- function(path) dir.create(path, showWarnings=FALSE, recursive=TRUE)
read_csv <- function(path) {
  assert_true(file.exists(path), paste("Required file not found:", path))
  read.csv(path, check.names=FALSE, stringsAsFactors=FALSE,
           na.strings=c("", "NA", "NaN", "NULL", "null"), fileEncoding="UTF-8-BOM")
}
write_csv <- function(x, path) {
  ensure_out(dirname(path)); utils::write.csv(x, path, row.names=FALSE, na="")
}
slug <- function(s) gsub("[^A-Za-z0-9_-]+", "_", s)
canon <- function(s) toupper(gsub("[^A-Za-z0-9]", "", trimws(s)))
get_group <- function(sample_id) sub("-[123]$", "", sample_id)
plot_save <- function(plot, path, width=10, height=6) {
  ensure_out(dirname(path))
  ggplot2::ggsave(path, plot=plot, width=width, height=height,
                  units="in", dpi=600, bg="white", limitsize=FALSE)
}
base_theme <- function() ggplot2::theme_bw(base_size=11, base_family="serif") +
  ggplot2::theme(plot.title=ggplot2::element_blank(),
                 strip.text=ggplot2::element_text(face="bold"),
                 panel.grid.minor=ggplot2::element_blank())
# Require exact biological IDs; never align unmatched rows by order.
validate_sample_ids <- function(ids, cfg, allow_subset=FALSE) {
  assert_true(!anyNA(ids) && !anyDuplicated(ids), "Sample identifiers missing/duplicated")
  assert_true(all(ids %in% cfg$samples), "Unexpected sample IDs; expected ND-1..3, HFDE-1..3, HFDM-1..3, HFDL-1..3")
  if(!allow_subset) assert_true(setequal(ids, cfg$samples), "Exactly 12 animal identifiers required")
}
# Already-normalized log2 matrix is the publication default. Never log2 twice.
load_matrix <- function(path, cfg) {
  raw <- read_csv(path)
  aliases <- c("accession","proteinid","uniprotaccession","uniprotid","proteinaccession")
  match_id <- which(canon(colnames(raw)) %in% toupper(aliases))
  assert_true(length(match_id)==1L, paste("Require one UniProt accession column in", basename(path)))
  acc <- trimws(as.character(raw[[match_id]]))
  assert_true(!anyNA(acc) && all(nzchar(acc)), "Missing protein accessions")
  assert_true(!anyDuplicated(acc), "Duplicate protein accessions: resolve upstream (never average automatically)")
  # Reject multi-protein tokens instead of assigning ambiguous IDs.
  assert_true(!any(grepl("[;,]", acc)), "Accession cell contains multiple IDs; resolve protein groups upstream")
  sample_ix <- match(canon(cfg$samples), canon(colnames(raw)))
  assert_true(all(!is.na(sample_ix)) && !anyDuplicated(sample_ix),
              paste("Require all 12 columns named ND-1..3, HFDE-1..3, HFDM-1..3, HFDL-1..3 in",basename(path)))
  z <- matrix(NA_real_, nrow=nrow(raw), ncol=12L, dimnames=list(acc,cfg$samples))
  for(i in seq_along(cfg$samples)) {
    old <- trimws(as.character(raw[[sample_ix[i]]]))
    old[old %in% c("", "-", "NA", "NaN", "NULL")] <- NA_character_
    numeric <- suppressWarnings(as.numeric(gsub(",", "",old, fixed=TRUE)))
    assert_true(!any(!is.na(old) & is.na(numeric)), paste("Invalid nonnumeric values in",cfg$samples[i]))
    z[,i] <- numeric
  }
  assert_true(all(is.finite(z[!is.na(z)])), "Nonfinite values detected")
  if(cfg$mode=="raw_linear") {
    z[z<=0] <- NA_real_  # invalid/non-detection intensity, not a numerical zero
    z <- log2(z)
    med <- apply(z,2,median,na.rm=TRUE)
    assert_true(all(is.finite(med)), "One or more samples has no observed protein measurements")
    z <- sweep(z, 2, med, FUN="-")
  } else {
    assert_true(cfg$mode=="already_median_normalized_log2", "Invalid config input scale")
  }
  assert_true(nrow(z)>3, "Need more than three proteins for PCA / differential analysis")
  z
}
# Reproducible Welch statistics. Missing data remain missing, no imputation.
welch_by_compartment <- function(mat, compartment, cfg) {
  blocks <- lapply(cfg$stages, function(stage){
    nd <- mat[,paste0("ND-",1:3),drop=FALSE]
    hfd <- mat[,paste0(stage,"-",1:3),drop=FALSE]
    one <- lapply(seq_len(nrow(mat)), function(i){
      a <- nd[i,is.finite(nd[i,])]
      b <- hfd[i,is.finite(hfd[i,])]
      n_nd <- length(a); n_hfd <- length(b)
      fc <- if(n_nd>0 && n_hfd>0) mean(b)-mean(a) else NA_real_
      eligible <- n_nd>=cfg$min_observations_per_group && n_hfd>=cfg$min_observations_per_group
      p <- if(eligible) tryCatch(stats::t.test(b,a,alternative="two.sided",var.equal=FALSE)$p.value,
                                 error=function(e) NA_real_) else NA_real_
      data.frame(accession=rownames(mat)[i], n_nd=n_nd, n_hfd=n_hfd,
                 log2fc=fc, p_value=p, eligible=eligible)
    })
    df <- do.call(rbind, one)
    df$q_bh <- p.adjust(df$p_value,method="BH") # within one contrast, valid p-values only
    df$dep <- !is.na(df$p_value) & df$p_value<cfg$dep_nominal_p &
              abs(df$log2fc)>=cfg$dep_min_abs_log2fc
    df$ipa_selected <- !is.na(df$p_value) & df$p_value<cfg$ipa_nominal_p &
              abs(df$log2fc)>cfg$ipa_min_abs_log2fc
    df$direction <- ifelse(df$dep & df$log2fc>0,"up",ifelse(df$dep & df$log2fc<0,"down","other"))
    df$stage <- stage; df$compartment <- compartment
    df
  })
  do.call(rbind, blocks)
}


# Input matrices and quality control
run_inputs <- function(cfg, root, out) {
  liver_path <- file.path(root,"data","Fig3_13_Liver_Log2_MedianNormalized.csv")
  ev_path <- file.path(root,"data","Fig3_13_EVs_Log2_MedianNormalized.csv")
  if(!all(file.exists(c(liver_path,ev_path)))) {
    stop(paste(
      "Missing normalized Fig3 matrices. Place both required source files in data/:",
      basename(liver_path),"and",basename(ev_path),
      "Consult the input file list."),call.=FALSE)
  }
  liver <- load_matrix(liver_path,cfg)
  ev <- load_matrix(ev_path,cfg)
  assert_true(identical(colnames(liver),colnames(ev)),"The paired animal-ID columns differ")
  mats <- list("Liver"=liver,"Urinary EVs"=ev)
  qc <- do.call(rbind, lapply(names(mats),function(comp){
    m <- mats[[comp]]
    data.frame(compartment=comp, accessions=nrow(m), samples=ncol(m),
               observed_cells=sum(!is.na(m)), missing_cells=sum(is.na(m)),
               complete_case_proteins=sum(rowSums(is.na(m))==0),
               min_observations_per_sample=min(colSums(!is.na(m))))
  }))
  write_csv(qc,file.path(out,"tables","00_input_qc.csv"))
  write_csv(data.frame(compartment=rep(names(mats),each=12),
                       sample_id=rep(cfg$samples,2),
                       observed_proteins=c(colSums(!is.na(liver)),colSums(!is.na(ev)))),
            file.path(out,"tables","00_sample_protein_coverage.csv"))
  write_csv(data.frame(compartment=rep(names(mats),sapply(mats,nrow)),
                       accession=unlist(lapply(mats,rownames))),
            file.path(out,"tables","00_source_accessions.csv"))
  mats
}


# Histology and serum biochemistry
# Independent panel-by-group measurements; rows are not treated as matched across panels.
# Input: data/Figure2_CtoF_Individual_Data.csv with columns Panel, Group, Animal_Row, Value.
run_figure2 <- function(cfg, root, out) {
  path <- file.path(root, "data", "Figure2_CtoF_Individual_Data.csv")
  if (!file.exists(path)) {
    message("Figure 2 skipped: data/Figure2_CtoF_Individual_Data.csv not supplied")
    return(NULL)
  }
  x <- read_csv(path)
  required_cols(x, c("Panel", "Group", "Animal_Row", "Value"), "Figure 2")
  x$Panel <- trimws(as.character(x$Panel))
  x$Group <- trimws(as.character(x$Group))
  x$Animal_Row <- trimws(as.character(x$Animal_Row))
  x$Value <- suppressWarnings(as.numeric(x$Value))
  assert_true(nrow(x) == 48L, "Figure 2 expects 48 selected observations (4 panels x 4 groups x 3)")
  assert_true(all(x$Panel %in% c("C", "D", "E", "F")), "Unexpected Figure 2 panel")
  assert_true(all(x$Group %in% cfg$groups), "Unexpected Figure 2 group")
  assert_true(all(is.finite(x$Value)), "Figure 2 has missing or nonnumeric measurements")
  assert_true(!anyDuplicated(x[, c("Panel", "Group", "Animal_Row")]),
              "Repeated observation identifiers within Figure 2 panel and group")
  tab <- table(factor(x$Panel, levels=c("C", "D", "E", "F")),
               factor(x$Group, levels=cfg$groups))
  assert_true(all(tab == 3L), "Figure 2 requires three selected observations per group in every panel")
  assert_true(all(x$Value[x$Panel == "C"] >= 0 & x$Value[x$Panel == "C"] <= 8),
              "NAS scores must be between 0 and 8")
  # The file's Panel D values are used as provided; no unit rescaling is applied.
  definitions <- data.frame(
    Panel=c("C", "D", "E", "F"),
    measure=c("NAS", "ORO_intensity_x1e5", "AST", "ALT"),
    axis=c("NAFLD Activity Score", "Oil Red O staining intensity (x 10^5)",
           "Serum AST (IU/L)", "Serum ALT (IU/L)"),
    stringsAsFactors=FALSE
  )
  write_csv(x, file.path(out, "tables", "Fig2_selected_individual_observations.csv"))
  stats_list <- list(); sum_list <- list(); tukey_list <- list()
  for (i in seq_len(nrow(definitions))) {
    panel <- definitions$Panel[i]
    label <- definitions$measure[i]
    d <- x[x$Panel == panel, c("Group", "Value", "Animal_Row")]
    d$Group <- factor(d$Group, levels=cfg$groups)
    fit <- stats::aov(Value ~ Group, data=d)
    sm <- summary(fit)[[1]]
    stats_list[[panel]] <- data.frame(
      panel=panel, measure=label,
      df_between=as.integer(sm$Df[1]), df_within=as.integer(sm$Df[2]),
      F=as.numeric(sm[["F value"]][1]), p_value=as.numeric(sm[["Pr(>F)"]][1])
    )
    per_group <- do.call(rbind,lapply(cfg$groups,function(g) {
      v <- d$Value[d$Group == g]
      data.frame(panel=panel, measure=label, group=g, n=length(v),
                 mean=mean(v), sd=stats::sd(v))
    }))
    per_group$group <- factor(per_group$group,levels=cfg$groups)
    sum_list[[panel]] <- per_group
    if (panel %in% c("C", "D")) {
      t <- as.data.frame(stats::TukeyHSD(fit, "Group")$Group)
      t$contrast <- rownames(t)
      t$panel <- panel
      t$measure <- label
      tukey_list[[panel]] <- t[, c("panel", "measure", "contrast", "diff", "lwr", "upr", "p adj")]
    }
    p <- ggplot2::ggplot(d, ggplot2::aes(Group, Value)) +
      ggplot2::geom_col(data=per_group, ggplot2::aes(x=group,y=mean),
                        inherit.aes=FALSE, width=.7,fill="#47768c") +
      ggplot2::geom_errorbar(data=per_group,
                             ggplot2::aes(x=group,ymin=mean-sd,ymax=mean+sd),
                             inherit.aes=FALSE,width=.23) +
      ggplot2::geom_point(position=ggplot2::position_jitter(width=.05,height=0),
                          size=2,shape=21,fill="white",color="gray40") +
      ggplot2::labs(x=NULL,y=definitions$axis[i]) + base_theme()
    plot_save(p,file.path(out,"figures",paste0("Fig2_",label,".pdf")),6,4.5)
    plot_save(p,file.path(out,"figures",paste0("Fig2_",label,".tiff")),6,4.5)
  }
  summary_stats <- do.call(rbind,stats_list)
  write_csv(summary_stats,file.path(out,"tables","Fig2_one_way_ANOVA.csv"))
  write_csv(do.call(rbind,sum_list),file.path(out,"tables","Fig2_mean_sd.csv"))
  write_csv(do.call(rbind,tukey_list),file.path(out,"tables","Fig2_Tukey_NAS_ORO.csv"))
  summary_stats
}

# Proteomic differential abundance and sample quality control
# pairwise-complete Spearman; exploratory Welch with BH within contrast.
run_figure3 <- function(mats,cfg,out) {
  tests <- do.call(rbind,lapply(names(mats),function(comp)
    welch_by_compartment(mats[[comp]],comp,cfg)))
  write_csv(tests,file.path(out,"tables","Fig3_all_Welch_contrasts_BH.csv"))
  selected <- tests[tests$ipa_selected,c("accession","compartment","stage","log2fc","p_value","q_bh")]
  write_csv(selected,file.path(out,"tables","IPA_input_p_lt_0_05_absFC_gt_0_5.csv"))
  counts <- do.call(rbind,lapply(split(tests,list(tests$compartment,tests$stage),drop=TRUE),function(z){
    data.frame(compartment=z$compartment[1],stage=z$stage[1],
               up=sum(z$direction=="up"),down=sum(z$direction=="down"),
               tested=sum(!is.na(z$p_value)),bh_q_lt_0_05=sum(!is.na(z$q_bh)&z$q_bh<.05))
  }))
  rownames(counts) <- NULL
  write_csv(counts,file.path(out,"tables","Fig3_DEP_counts.csv"))
  pca_audit <- list(); cor_audit <- list()
  for(comp in names(mats)) {
    m <- mats[[comp]]
    good <- m[stats::complete.cases(m),,drop=FALSE]
    assert_true(nrow(good)>2,"Insufficient complete-case proteins for PCA")
    pca <- stats::prcomp(t(good),center=TRUE,scale.=FALSE)
    pct <- 100*(pca$sdev^2)/sum(pca$sdev^2)
    pc <- data.frame(sample_id=rownames(pca$x),group=get_group(rownames(pca$x)),
                     PC1=pca$x[,1],PC2=pca$x[,2],compartment=comp)
    pca_audit[[comp]] <- data.frame(compartment=comp,complete_case_proteins=nrow(good),
                                    PC1_percent=pct[1],PC2_percent=pct[2],PC12_percent=sum(pct[1:2]))
    write_csv(pc,file.path(out,"tables",paste0("Fig3_PCA_scores_",slug(comp),".csv")))
    # Group centroids are marked by crosses; dashed lines connect group means.
    centroids <- stats::aggregate(cbind(PC1,PC2) ~ group, data=pc, FUN=mean)
    centroids$group <- factor(centroids$group,levels=cfg$groups)
    centroids <- centroids[order(centroids$group),,drop=FALSE]
    write_csv(centroids,file.path(out,"tables",paste0("Fig3_PCA_centroids_",slug(comp),".csv")))
    p1 <- ggplot2::ggplot(pc,ggplot2::aes(PC1,PC2,color=group)) +
      ggplot2::geom_path(data=centroids,
                         mapping=ggplot2::aes(PC1,PC2,group=1),inherit.aes=FALSE,
                         color="gray50",linetype="dashed",linewidth=.4) +
      ggplot2::geom_point(size=2.6) +
      ggplot2::geom_point(data=centroids,
                           mapping=ggplot2::aes(PC1,PC2,color=group),
                           inherit.aes=FALSE,shape=4,size=3.4,stroke=1.1) +
      ggplot2::labs(x=sprintf("PC1 (%.2f%%)",pct[1]),y=sprintf("PC2 (%.2f%%)",pct[2]),color="Group") + base_theme()
    plot_save(p1,file.path(out,"figures",paste0("Fig3_PCA_",slug(comp),".pdf")),6,5)
    plot_save(p1,file.path(out,"figures",paste0("Fig3_PCA_",slug(comp),".tiff")),6,5)
    cm <- stats::cor(m,method="spearman",use="pairwise.complete.obs")
    pair_n <- crossprod(!is.na(m))
    write_csv(data.frame(sample_id=rownames(cm),cm,check.names=FALSE),
              file.path(out,"tables",paste0("Fig3_Spearman_",slug(comp),".csv")))
    write_csv(data.frame(sample_id=rownames(pair_n),pair_n,check.names=FALSE),
              file.path(out,"tables",paste0("Fig3_Spearman_PairN_",slug(comp),".csv")))
    ix <- upper.tri(cm)
    cor_audit[[comp]] <- data.frame(compartment=comp,
                                   spearman_min=min(cm[ix],na.rm=TRUE),
                                   spearman_max=max(cm[ix],na.rm=TRUE))
    cmap <- data.frame(sample1=rep(rownames(cm),times=ncol(cm)),
                       sample2=rep(colnames(cm),each=nrow(cm)),rho=as.vector(cm))
    cmap$sample1 <- factor(cmap$sample1,levels=rev(cfg$samples))
    cmap$sample2 <- factor(cmap$sample2,levels=cfg$samples)
    ph <- ggplot2::ggplot(cmap,ggplot2::aes(sample2,sample1,fill=rho))+
      ggplot2::geom_tile(color="white")+
      ggplot2::scale_fill_gradient(low="#eaf2f7",high="#20618e",
                                   limits=c(0,1),na.value="gray85")+
      ggplot2::coord_equal()+ggplot2::labs(x=NULL,y=NULL,fill="Spearman rho")+
      base_theme()+ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45,hjust=1))
    plot_save(ph,file.path(out,"figures",paste0("Fig3_Spearman_",slug(comp),".pdf")),7,6.5)
  }
  write_csv(do.call(rbind,pca_audit),file.path(out,"tables","Fig3_PCA_explained_variance.csv"))
  write_csv(do.call(rbind,cor_audit),file.path(out,"tables","Fig3_correlation_ranges.csv"))
  vol <- tests[!is.na(tests$p_value) & is.finite(tests$log2fc),]
  vol$minus_log10p <- -log10(pmax(vol$p_value,.Machine$double.xmin))
  vol$classification <- ifelse(vol$dep, vol$compartment, "Other")
  # Keep stage panels in experimental order and report counts from Welch tests.
  vol$stage <- factor(vol$stage, levels=cfg$stages)
  counts$stage <- factor(counts$stage, levels=cfg$stages)
  counts$compartment <- factor(counts$compartment, levels=cfg$compartments)
  counts$label <- sprintf("Up: %d   Down: %d", counts$up, counts$down)
  p <- ggplot2::ggplot(vol,ggplot2::aes(log2fc,minus_log10p,color=classification)) +
    ggplot2::geom_point(alpha=0.72,size=0.65) +
    ggplot2::geom_text(data=counts,
                       mapping=ggplot2::aes(x=Inf,y=Inf,label=label),
                       inherit.aes=FALSE,hjust=1.08,vjust=1.4,
                       size=2.8,color="black") +
    ggplot2::facet_grid(compartment~stage,scales="free_y") +
    ggplot2::geom_vline(xintercept=c(-cfg$dep_min_abs_log2fc,cfg$dep_min_abs_log2fc),
                        linetype=2,color="gray60") +
    ggplot2::geom_hline(yintercept=-log10(cfg$dep_nominal_p),
                        linetype=2,color="gray60") +
    ggplot2::scale_color_manual(values=c("Liver"="#246c89",
                                          "Urinary EVs"="#d37644",
                                          "Other"="gray75"),drop=FALSE) +
    ggplot2::labs(x="log2 fold change vs ND", y="-log10 nominal p",color="Classification") +
    base_theme()
  plot_save(p,file.path(out,"figures","Fig3_volcano_six_contrasts.pdf"),13,7)
  plot_save(p,file.path(out,"figures","Fig3_volcano_six_contrasts.tiff"),13,7)
  list(tests=tests,counts=counts,pca=do.call(rbind,pca_audit),cor=do.call(rbind,cor_audit))
}


# Pathway analysis
run_figure4 <- function(cfg,root,out) {
  path <- file.path(root,"data","ipa_2026_six_panel.csv")
  if(!file.exists(path)) {message("Figure 4 skipped: no current 2026 curated IPA table");return(NULL)}
  x <- read_csv(path)
  required_cols(x,c("compartment","stage","pathway","minus_log10_p","zscore","source_file"),"IPA")
  assert_true(nrow(x)>0,"IPA file contains no rows")
  assert_true(all(x$stage %in% cfg$stages),"IPA must use stages HFDE HFDM HFDL")
  assert_true(all(x$compartment %in% cfg$compartments),"IPA must use compartment Liver or Urinary EVs")
  assert_true(!anyNA(x$pathway) && all(nzchar(trimws(x$pathway))),
              "IPA rows need pathway name")
  assert_true(!anyNA(x$source_file) && all(nzchar(trimws(x$source_file))),
              "IPA rows require traceable source filenames")
  # Only use IPA source files associated with the present HFD cohort.
  assert_true(!any(grepl("fruc|2025",x$source_file,ignore.case=TRUE)),
              "IPA input includes source files from another analysis batch")
  x$minus_log10_p <- suppressWarnings(as.numeric(x$minus_log10_p))
  x$zscore <- suppressWarnings(as.numeric(x$zscore))
  assert_true(all(is.finite(x$minus_log10_p)) && all(x$minus_log10_p>=0),
              "IPA significance must be finite -log10(p) >= 0")
  assert_true(max(x$minus_log10_p)<=9,
              "IPA figure shared scale is 0-9; a value exceeds 9 and needs source review")
  assert_true(!anyDuplicated(paste(x$compartment,x$stage,x$pathway,sep="|")),
              "Duplicate IPA pathway within a panel; resolve manually")
  groups <- expand.grid(compartment=cfg$compartments,stage=cfg$stages,stringsAsFactors=FALSE)
  present <- paste(x$compartment,x$stage)
  assert_true(all(paste(groups$compartment,groups$stage) %in% present),
              "All six panels (Liver + Urinary EVs x HFDE/HFDM/HFDL) must have rows")
  assert_true(all(x$minus_log10_p > -log10(0.05)),
              "This curated figure should contain only IPA pathways with nominal p < 0.05")
  # Retain pathway labels and z-scores from the source table.
  x$direction <- ifelse(!is.na(x$zscore) & x$zscore>=2,"Predicted activation",
                        ifelse(!is.na(x$zscore) & x$zscore<=-2,"Predicted inhibition",
                               "Not predicted / unavailable"))
  x$z_label <- ifelse(is.na(x$zscore),"—",sprintf("%+.2f",x$zscore))
  x$compartment <- factor(x$compartment,levels=cfg$compartments)
  x$stage <- factor(x$stage,levels=cfg$stages)
  # Align identical pathway labels between the three stage panels within compartment.
  x$pathway_key <- paste(x$compartment, x$pathway,sep=" ::: ")
  path_levels <- unique(x$pathway_key[order(x$compartment,x$pathway)])
  x$pathway_key <- factor(x$pathway_key,levels=rev(path_levels))
  p <- ggplot2::ggplot(x,ggplot2::aes(y=pathway_key)) +
    ggplot2::geom_point(ggplot2::aes(x=1,size=minus_log10_p,fill=compartment),
                        shape=21,color="gray70",stroke=.15) +
    ggplot2::geom_text(ggplot2::aes(x=2,label=z_label,color=direction),
                       size=3,fontface="bold") +
    ggplot2::facet_grid(compartment~stage,scales="free_y",space="free_y") +
    ggplot2::scale_x_continuous(limits=c(.70,2.30),breaks=c(1,2),
                                labels=c("Enrichment", "IPA z"),expand=c(0,0))+
    ggplot2::scale_y_discrete(labels=function(z) sub("^.* ::: ","",z)) +
    ggplot2::scale_size_continuous(limits=c(0,9),range=c(1.4,7),name="-log10(p)") +
    ggplot2::scale_fill_manual(values=c("Liver"="#246c89","Urinary EVs"="#d37644"),
                               guide="none") +
    ggplot2::scale_color_manual(values=c("Predicted activation"="#c56a21",
                                         "Predicted inhibition"="#2561a0",
                                         "Not predicted / unavailable"="#666666"),
                                 name="IPA prediction") +
    ggplot2::labs(x=NULL,y=NULL) + base_theme() +
    ggplot2::theme(axis.ticks.y=ggplot2::element_blank(),
                   panel.grid=ggplot2::element_blank(),
                   strip.text=ggplot2::element_text(face="bold"),
                   axis.text.y=ggplot2::element_text(size=8),
                   axis.text.x=ggplot2::element_text(size=8),
                   legend.position="bottom")
  plot_save(p,file.path(out,"figures","Fig4_IPA_six_panel.pdf"),16,10)
  plot_save(p,file.path(out,"figures","Fig4_IPA_six_panel.tiff"),16,10)
  write_csv(x,file.path(out,"tables","Fig4_curated_IPA_provenance_and_z.csv"))
  write_csv(as.data.frame(table(x$compartment,x$stage)),file.path(out,"tables","Fig4_panel_coverage.csv"))
  x
}


# Cross-compartment comparison
# Shared-accession and late-stage cross-compartment comparisons.
run_figure5 <- function(mats,fig3,cfg,out) {
  shared <- sort(intersect(rownames(mats[["Liver"]]),rownames(mats[["Urinary EVs"]])))
  write_csv(data.frame(accession=shared),file.path(out,"tables","Fig5_all_shared_accessions.csv"))
  ls <- subset(fig3$tests,compartment=="Liver" & stage=="HFDL",
               select=c("accession","n_nd","n_hfd","log2fc","p_value","eligible"))
  ev <- subset(fig3$tests,compartment=="Urinary EVs" & stage=="HFDL",
               select=c("accession","n_nd","n_hfd","log2fc","p_value","eligible"))
  colnames(ls)[-1] <- paste0("liver_",colnames(ls)[-1])
  colnames(ev)[-1] <- paste0("ev_",colnames(ev)[-1])
  joint <- merge(data.frame(accession=shared),ls,by="accession",all.x=TRUE)
  joint <- merge(joint,ev,by="accession",all.x=TRUE)
  joint$joint_eligible <- joint$liver_eligible & joint$ev_eligible &
      is.finite(joint$liver_log2fc) & is.finite(joint$ev_log2fc)
  write_csv(joint,file.path(out,"tables","Fig5_shared_joint_eligibility.csv"))
  joint <- joint[which(joint$joint_eligible),,drop=FALSE]
  assert_true(nrow(joint)>3,"Fewer than 4 jointly eligible proteins; verify inputs")
  joint$quadrant <- ifelse(joint$liver_log2fc>0 & joint$ev_log2fc>0,"Q1",
                    ifelse(joint$liver_log2fc<0 & joint$ev_log2fc>0,"Q2",
                    ifelse(joint$liver_log2fc<0 & joint$ev_log2fc<0,"Q3",
                    ifelse(joint$liver_log2fc>0 & joint$ev_log2fc<0,"Q4","Axis"))))
  write_csv(joint,file.path(out,"tables","Fig5_HFDL_joint_eligible_and_quadrants.csv"))
  counts <- table(factor(joint$quadrant,levels=c("Q1","Q2","Q3","Q4","Axis")))
  counts_df <- data.frame(quadrant=names(counts),n=as.integer(counts))
  write_csv(counts_df,file.path(out,"tables","Fig5_quadrant_counts.csv"))
  pear <- cor.test(joint$liver_log2fc,joint$ev_log2fc,method="pearson")
  spear <- suppressWarnings(cor.test(joint$liver_log2fc,joint$ev_log2fc,method="spearman",exact=FALSE))
  stats_df <- data.frame(n_shared=length(shared),n_joint=nrow(joint),
       pearson_r=unname(pear$estimate),pearson_p=pear$p.value,
       spearman_rho=unname(spear$estimate),spearman_p=spear$p.value)
  write_csv(stats_df,file.path(out,"tables","Fig5_correlation_stats.csv"))
  p <- ggplot2::ggplot(joint,ggplot2::aes(liver_log2fc,ev_log2fc,color=quadrant))+
    ggplot2::geom_hline(yintercept=0,linetype="dashed",color="gray65")+
    ggplot2::geom_vline(xintercept=0,linetype="dashed",color="gray65")+
    ggplot2::geom_point(size=2.4)+
    ggplot2::labs(x="Liver log2FC: HFDL vs ND",y="Urinary EV preparation log2FC: HFDL vs ND",
                  color="Directional quadrant")+
    base_theme()
  ann <- joint[joint$accession %in% c("P20059","P17475","P02761"),,drop=FALSE]
  if(nrow(ann)) {
    ann$label <- ifelse(ann$accession=="P20059","HPX",
                        ifelse(ann$accession=="P17475","SERPINA1",ann$accession))
    p <- p + ggplot2::geom_text(data=ann,ggplot2::aes(label=label),
                                hjust=-.15,vjust=-.25,check_overlap=TRUE,size=3)
  }
  plot_save(p,file.path(out,"figures","Fig5_AB_shared_scatter.pdf"),7,6)
  plot_save(p,file.path(out,"figures","Fig5_AB_shared_scatter.tiff"),7,6)
  con <- joint[joint$quadrant %in% c("Q1","Q3"),,drop=FALSE]
  con <- con[order(-con$ev_log2fc),,drop=FALSE]
  write_csv(con,file.path(out,"tables","Fig5_C_concordant_urinaryEV_rank.csv"))
  con$accession <- factor(con$accession,levels=rev(con$accession))
  p2 <- ggplot2::ggplot(con,ggplot2::aes(accession,ev_log2fc,fill=quadrant))+
    ggplot2::geom_col() + ggplot2::coord_flip() +
    ggplot2::labs(x="UniProt accession",y="Urinary EV preparation log2FC: HFDL vs ND")+base_theme()
  plot_save(p2,file.path(out,"figures","Fig5_C_concordant_ranking.pdf"),7,6)
  plot_save(p2,file.path(out,"figures","Fig5_C_concordant_ranking.tiff"),7,6)
  list(shared=shared,joint=joint,stats=stats_df,quadrants=counts_df,concordant=con)
}


# Candidate protein analyses
read_candidates <- function(root) {
  path <- file.path(root,"data","candidate_accessions.csv")
  x <- read_csv(path)
  required_cols(x,c("symbol","accession"),"candidate accession map")
  x$symbol <- toupper(trimws(as.character(x$symbol)))
  x$accession <- trimws(as.character(x$accession))
  x$accession[is.na(x$accession)] <- ""
  assert_true(!anyDuplicated(x$symbol),"Candidate symbols are duplicated")
  x
}
accession_for <- function(m, symbol) {
  a <- m$accession[match(symbol,m$symbol)]
  if(length(a)==0 || is.na(a) || !nzchar(a)) return(NA_character_)
  a
}
run_figure6 <- function(mats,cfg,root,out) {
  map_file <- file.path(root, "data", "candidate_accessions.csv")
  if (!file.exists(map_file)) {
    message("Candidate analysis not run: candidate accession table is unavailable")
    return(NULL)
  }
  cmap <- read_candidates(root)
  candidates_a <- c("HPX","SERPINA1","GSTP1")
  values <- list()
  for(comp in cfg$compartments) {
    mat <- mats[[comp]]
    for(sym in candidates_a) {
      id <- accession_for(cmap,sym)
      if(is.na(id)) {warning("Figure 6A candidate missing accession map: ",sym);next}
      if(!id %in% rownames(mat)) {warning("Figure 6A not found in ",comp,": ",sym," / ",id);next}
      nd <- mat[id,paste0("ND-",1:3)]
      assert_true(any(is.finite(nd)),paste("No valid ND baseline for",sym,comp))
      centered <- mat[id,]-mean(nd,na.rm=TRUE)
      values[[length(values)+1]] <- data.frame(compartment=comp,symbol=sym,
        accession=id,sample_id=names(centered),group=get_group(names(centered)),
        delta_log2=as.numeric(centered))
    }
  }
  if(length(values)==0) {message("Figure 6A not run: no candidates resolved");return(NULL)}
  traj <- do.call(rbind,values)
  traj$group <- factor(traj$group,levels=cfg$groups)
  summary <- do.call(rbind,lapply(split(traj,interaction(traj$compartment,traj$symbol),drop=TRUE),function(z){
    do.call(rbind,lapply(cfg$groups,function(g){
      v <- z$delta_log2[z$group==g]
      v <- v[is.finite(v)]
      data.frame(compartment=z$compartment[1],symbol=z$symbol[1],group=g,
                 n=length(v),mean=if(length(v)>0) mean(v) else NA_real_,
                 sd=if(length(v)>=2) stats::sd(v) else NA_real_)
    }))
  }))
  summary$group <- factor(summary$group,levels=cfg$groups)
  write_csv(traj,file.path(out,"tables","Fig6A_individual_observed_centered_log2.csv"))
  write_csv(summary,file.path(out,"tables","Fig6A_stage_means_SD.csv"))
  p <- ggplot2::ggplot(summary,ggplot2::aes(group,mean,group=1)) +
    ggplot2::geom_hline(yintercept=0,color="gray75",linetype=3) +
    ggplot2::geom_line(color="gray55") +
    ggplot2::geom_point(data=traj,
                        mapping=ggplot2::aes(x=group,y=delta_log2),
                        inherit.aes=FALSE,shape=1,color="gray45",size=1.7,
                        position=ggplot2::position_jitter(width=.045,height=0),
                        na.rm=TRUE) +
    ggplot2::geom_point(size=2.1,color="#256a87") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin=mean-sd,ymax=mean+sd),width=.15,na.rm=TRUE)+
    ggplot2::facet_grid(compartment~symbol,scales="free_y")+
    ggplot2::labs(x="Independent experimental groups",y="Normalized log2 abundance relative to ND mean")+
    base_theme()
  plot_save(p,file.path(out,"figures","Fig6A_candidate_stage_means.pdf"),12,7)
  plot_save(p,file.path(out,"figures","Fig6A_candidate_stage_means.tiff"),12,7)
  result <- list(trajectory=traj,summary=summary,rf=NULL,nas=NULL)
  # Feature ranking uses the mapped UniProt accessions.
  rf_symbols <- c("HPX","CTSD","C3","A1M")
  rf_ids <- vapply(rf_symbols,function(sym) accession_for(cmap,sym),character(1))
  mat_ev <- mats[["Urinary EVs"]]
  if(anyNA(rf_ids) || !all(rf_ids %in% rownames(mat_ev))) {
    warning("Figure 6B RF skipped: verify C3, CTSD, A1M and HPX UniProt IDs in candidate_accessions.csv")
  } else {
    # Rows are independent animals; columns are the four features.
    X <- t(mat_ev[rf_ids,,drop=FALSE])
    colnames(X) <- rf_symbols
    assert_true(nrow(X)==12,"RF requires 12 biological samples")
    if(!all(is.finite(X))) {
      warning("Figure 6B skipped: candidate data have missing values; no imputation")
    } else if(!requireNamespace("randomForest",quietly=TRUE)) {
      warning("Figure 6B skipped: install.packages('randomForest')")
    } else {
      group <- factor(get_group(rownames(X)),levels=cfg$groups)
      set.seed(cfg$rf_seed)
      rf <- randomForest::randomForest(x=as.data.frame(X),y=group,
              ntree=cfg$rf_trees,mtry=cfg$rf_mtry,importance=TRUE)
      imp <- randomForest::importance(rf,type=2,scale=FALSE)
      rfout <- data.frame(symbol=rownames(imp),MeanDecreaseGini=as.numeric(imp[,1]))
      rfout <- rfout[order(-rfout$MeanDecreaseGini),,drop=FALSE]
      write_csv(rfout,file.path(out,"tables","Fig6B_RF_MeanDecreaseGini.csv"))
      write_csv(data.frame(sample_id=rownames(X),group=as.character(group),X,check.names=FALSE),
                file.path(out,"tables","Fig6B_RF_input_12_animals.csv"))
      imp_plot <- ggplot2::ggplot(rfout,ggplot2::aes(x=reorder(symbol,MeanDecreaseGini),y=MeanDecreaseGini))+
        ggplot2::geom_col(fill="#3f728b")+ggplot2::coord_flip()+
        ggplot2::labs(x=NULL,y="Mean Decrease Gini (exploratory)")+base_theme()
      plot_save(imp_plot,file.path(out,"figures","Fig6B_RF_feature_importance.pdf"),6,4.5)
      plot_save(imp_plot,file.path(out,"figures","Fig6B_RF_feature_importance.tiff"),6,4.5)
      result$rf <- rfout
    }
  }
  # Join histology and proteomics only when an independently verified animal-ID map exists.
  nas_path <- file.path(root,"data","nas_animal_matched.csv")
  hpx <- accession_for(cmap,"HPX")
  if(!file.exists(nas_path)) {
    message("Figure 6C skipped: no verified animal-level NAS mapping supplied")
  } else if(is.na(hpx) || !hpx %in% rownames(mat_ev)) {
    warning("Figure 6C skipped: no exact urinary-EV HPX UniProt accession")
  } else {
    nas <- read_csv(nas_path)
    required_cols(nas,c("sample_id","NAS"),"NAS")
    nas$sample_id <- as.character(nas$sample_id)
    validate_sample_ids(nas$sample_id,cfg)
    nas$NAS <- suppressWarnings(as.numeric(nas$NAS))
    assert_true(all(is.finite(nas$NAS)) && all(nas$NAS>=0 & nas$NAS<=8),
                "Expected exactly 12 valid 0-8 NAFLD Activity Scores")
    df <- data.frame(sample_id=colnames(mat_ev),ev_hpx_log2=as.numeric(mat_ev[hpx,]))
    df <- merge(df,nas[,c("sample_id","NAS")],by="sample_id",sort=FALSE)
    df <- df[match(cfg$samples,df$sample_id),]
    df$group <- factor(get_group(df$sample_id),levels=cfg$groups)
    assert_true(nrow(df)==12 && all(is.finite(df$ev_hpx_log2)),
                "HPX/NAS correlation requires 12 matched nonmissing observations")
    ct <- cor.test(df$ev_hpx_log2,df$NAS,method="pearson",alternative="two.sided")
    stat <- data.frame(n=nrow(df),pearson_r=unname(ct$estimate),p_value=ct$p.value,
                        lower95=ct$conf.int[1],upper95=ct$conf.int[2])
    write_csv(df,file.path(out,"tables","Fig6C_animal_matched_HPX_NAS.csv"))
    write_csv(stat,file.path(out,"tables","Fig6C_Pearson_HPX_NAS_stats.csv"))
    pp <- ggplot2::ggplot(df,ggplot2::aes(NAS,ev_hpx_log2,color=group))+
      ggplot2::geom_point(size=2.8)+
      ggplot2::geom_smooth(ggplot2::aes(group=1),method="lm",se=TRUE,
                           color="black",fill="gray70",inherit.aes=TRUE)+
      ggplot2::labs(x="Total NAFLD Activity Score (NAS)",
                    y="Urinary EV HPX (normalized log2 LFQ)",color="Group")+
      base_theme()
    plot_save(pp,file.path(out,"figures","Fig6C_HPX_vs_NAS.pdf"),6,5)
    plot_save(pp,file.path(out,"figures","Fig6C_HPX_vs_NAS.tiff"),6,5)
    result$nas <- stat
  }
  result
}

# Run analyses ------------------------------------------------------------

run_proteomics_analysis <- function(project_dir = getwd()) {
  root <- normalizePath(project_dir, mustWork = TRUE)
  input_dir <- file.path(root, "data")
  if (!dir.exists(input_dir)) {
    stop("Create a local data/ directory and add the required input tables.",
         call. = FALSE)
  }

  output_dir <- file.path(root, "results", format(Sys.time(), "%Y%m%d_%H%M%S"))
  ensure_out(output_dir)

  matrices <- run_inputs(CONFIG, root, output_dir)
  histology <- run_figure2(CONFIG, root, output_dir)
  proteomics <- run_figure3(matrices, CONFIG, output_dir)
  pathways <- run_figure4(CONFIG, root, output_dir)
  concordance <- run_figure5(matrices, proteomics, CONFIG, output_dir)
  candidates <- run_figure6(matrices, CONFIG, root, output_dir)

  summary <- data.frame(
    measure = c("Liver accessions", "Urinary EV accessions",
                "Shared accessions", "HFDL jointly eligible accessions",
                "HFDL fold-change Pearson r", "HFDL fold-change Spearman rho"),
    value = c(nrow(matrices[["Liver"]]), nrow(matrices[["Urinary EVs"]]),
              length(concordance$shared), nrow(concordance$joint),
              concordance$stats$pearson_r, concordance$stats$spearman_rho)
  )
  if (!is.null(candidates) && !is.null(candidates$nas)) {
    summary <- rbind(summary, data.frame(
      measure = "HPX versus NAS Pearson r", value = candidates$nas$pearson_r))
  }
  write_csv(summary, file.path(output_dir, "tables", "analysis_summary.csv"))

  files <- list.files(input_dir, full.names = TRUE)
  files <- files[!file.info(files)$isdir]
  if (length(files)) {
    manifest <- data.frame(file = basename(files),
                           md5 = unname(tools::md5sum(files)))
    write_csv(manifest, file.path(output_dir, "tables", "input_checksums.csv"))
  }
  writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))
  message("Output saved to: ", output_dir)
  invisible(list(matrices=matrices, histology=histology, proteomics=proteomics,
                 pathways=pathways, concordance=concordance, candidates=candidates,
                 output_dir=output_dir))
}

analysis <- run_proteomics_analysis()
