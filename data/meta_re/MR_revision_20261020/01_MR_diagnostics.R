# 01_MR_diagnostics.R
# 在 RStudio 按代码块逐行运行。可直接接在 MR.R 后，也可新会话独立运行。
# 不要重新运行原 MR.R（它会覆盖旧文件）。这里只读取旧缓存。
# 所有新结果进入 meta_re 的独立运行目录；不修改旧缓存。
SRC <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta"
ROOT <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_revision_20261020"
# 此电脑已有的包库；若你的 RStudio 已正确加载，可保留此行。
user_lib <- "C:/Users/19104/AppData/Local/R/win-library/4.5"
if (dir.exists(user_lib)) .libPaths(unique(c(.libPaths(), user_lib)))
needed <- c("TwoSampleMR", "ggplot2")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing packages: ", paste(missing, collapse=", "),
                         ". See README; install before continuing.")
set.seed(20261020)
# tempfile() 只生成唯一目录名，所有实际文件均写到 ROOT。
RUN <- tempfile(pattern=paste0("diagnostics_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_"), tmpdir=ROOT)
dir.create(RUN, recursive=TRUE, showWarnings=FALSE)
csv <- function(x, name, folder=RUN) write.csv(x, file.path(folder,name), row.names=FALSE, na="", fileEncoding="UTF-8")
read_env <- function(path) { e <- new.env(parent=baseenv()); load(path,envir=e); e }
exp_env <- read_env(file.path(SRC,"exposure_dat2.Rdata"))
exposure_master <- exp_env$exposure_dat # 保存完整上游暴露，不随结局删减
candidate_genes <- read_env(file.path(SRC,"meta_genes.Rdata"))$meta_genes
csv(exposure_master, "exposure_master.csv")
csv(data.frame(gene=candidate_genes), "candidate_gene_family.csv")

# 函数是为避免对不同基因/队列复制粘贴；后续调用可以逐行运行。
analyse_mr <- function(h, label, output_root=RUN) {
  out <- file.path(output_root,label)
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  req <- c("SNP","id.exposure","id.outcome","exposure","outcome","mr_keep",
           "beta.exposure","se.exposure","beta.outcome","se.outcome")
  stopifnot(all(req %in% names(h)))
  h$F_wald <- (h$beta.exposure/h$se.exposure)^2
  h$qc_keep <- !is.na(h$mr_keep) & h$mr_keep &
    is.finite(h$beta.exposure) & h$beta.exposure!=0 &
    is.finite(h$se.exposure) & h$se.exposure>0 &
    is.finite(h$beta.outcome) & is.finite(h$se.outcome) & h$se.outcome>0 &
    is.finite(h$F_wald) & h$F_wald>10
  csv(h,"all_harmonised_with_QC.csv",out)
  d <- h[h$qc_keep,,drop=FALSE]
  key <- paste(d$id.exposure,d$id.outcome,d$SNP)
  if (anyDuplicated(key)) stop("Duplicate exposure-outcome-SNP rows; resolve before analysis.")
  if (!nrow(d)) stop("No usable instruments.")
  groups <- split(d, interaction(d$id.exposure,d$id.outcome,drop=TRUE))
  primary <- diagnostics <- sensitivity <- list()
  for (j in seq_along(groups)) {
    x <- groups[[j]]
    n <- nrow(x)
    prefix <- gsub("[^A-Za-z0-9_.-]","_",paste(x$exposure[1],x$id.outcome[1],sep="_"))
    method <- if(n==1) "mr_wald_ratio" else "mr_ivw"
    rr <- TwoSampleMR::mr(x,method_list=method)
    if(nrow(rr)!=1) stop("Primary estimator failed: ",prefix)
    rr <- TwoSampleMR::generate_odds_ratios(rr)
    rr$min_F_wald <- min(x$F_wald)
    rr$max_F_wald <- max(x$F_wald)
    rr$SNPs <- paste(x$SNP,collapse=";")
    primary[[j]] <- rr
    diag <- data.frame(exposure=x$exposure[1], id.exposure=x$id.exposure[1],
      id.outcome=x$id.outcome[1], nsnp=n, Q=NA_real_, Q_df=NA_real_, Q_pval=NA_real_,
      egger_intercept=NA_real_, egger_se=NA_real_, egger_pval=NA_real_,
      I2GX=NA_real_, Q_status="Not estimable: one SNP", 
      Egger_status="Not estimable: fewer than three SNPs", 
      LOO_status="Not estimable: deleting sole SNP leaves none")
    if(n>=2) {
      q <- TwoSampleMR::mr_heterogeneity(x,method_list="mr_ivw")
      if(nrow(q)) {diag$Q<-q$Q[1];diag$Q_df<-q$Q_df[1];diag$Q_pval<-q$Q_pval[1]}
      diag$Q_status <- if(is.finite(diag$Q_pval)) "Computed; low power with few SNPs" else "Failed/degenerate"
    }
    if(n>=3) {
      eg <- TwoSampleMR::mr_pleiotropy_test(x)
      if(nrow(eg)) {diag$egger_intercept<-eg$egger_intercept[1];diag$egger_se<-eg$se[1];diag$egger_pval<-eg$pval[1]}
      diag$Egger_status <- if(is.finite(diag$egger_pval)) "Computed; not proof of absence of pleiotropy" else "Failed/degenerate"
      # I2GX 使用方向统一后的暴露效应，提示 Egger 的测量误差风险。
      wx <- 1/x$se.exposure^2
      qx <- sum(wx*(abs(x$beta.exposure)-weighted.mean(abs(x$beta.exposure),wx))^2)
      diag$I2GX <- if(qx>0) max(0,(qx-(n-1))/qx) else 0
      sensitivity[[j]] <- TwoSampleMR::generate_odds_ratios(TwoSampleMR::mr(x,
        method_list=c("mr_egger_regression","mr_weighted_median")))
    }
    # 包原生 LOO 对 2 SNP 只给 All；这里显式删除，并用剩下的单 SNP Wald ratio。
    if(n>=2) {
      loo <- do.call(rbind,lapply(seq_len(n),function(k) {
        z <- x[-k,,drop=FALSE]
        r <- TwoSampleMR::mr(z,method_list=if(nrow(z)==1) "mr_wald_ratio" else "mr_ivw")
        if(nrow(r)!=1) stop("LOO failed: ",prefix)
        data.frame(omitted=x$SNP[k], remaining=nrow(z), method=r$method,b=r$b,se=r$se,pval=r$pval)
      }))
      loo <- rbind(loo,data.frame(omitted="All SNPs",remaining=n,method=rr$method,b=rr$b,se=rr$se,pval=rr$pval))
      loo$OR <- exp(loo$b); loo$lower <- exp(loo$b-1.96*loo$se); loo$upper <- exp(loo$b+1.96*loo$se)
      csv(loo,paste0(prefix,"_leave_one_out.csv"),out)
      loo$omitted_plot <- factor(loo$omitted, levels=rev(loo$omitted))
      p <- ggplot2::ggplot(loo,ggplot2::aes(x=b,y=omitted_plot))+
        ggplot2::geom_vline(xintercept=0,linetype=2,color="grey50")+
        ggplot2::geom_segment(ggplot2::aes(x=b-1.96*se,xend=b+1.96*se,yend=omitted_plot))+
        ggplot2::geom_point()+ggplot2::theme_bw()+
        ggplot2::labs(x="MR log odds ratio (95% CI)",y="Omitted SNP",title=prefix,
          subtitle=if(n==2) "Two SNPs: each deletion leaves a single Wald ratio" else "Leave-one-out IVW")
      ggplot2::ggsave(file.path(out,paste0(prefix,"_leave_one_out.pdf")),p,width=8,height=max(3,0.3*n+2))
      diag$LOO_status <- if(n==2) "Descriptive only: deletion leaves single-SNP Wald ratios" else "Computed"
    }
    diagnostics[[j]] <- diag
  }
  primary <- do.call(rbind,primary)
  # 每个队列中，每个暴露只保留一个预先规定的主估计；不把各敏感性方法当独立检验。
  primary$BH_within_outcome <- NA_real_
  primary$Bonferroni_within_outcome <- NA_real_
  primary$Bonferroni_87_candidates <- NA_real_
  for(o in unique(primary$id.outcome)) {
    ix <- which(primary$id.outcome==o)
    primary$BH_within_outcome[ix] <- p.adjust(primary$pval[ix],"BH")
    primary$Bonferroni_within_outcome[ix] <- p.adjust(primary$pval[ix],"bonferroni")
    primary$Bonferroni_87_candidates[ix] <- p.adjust(primary$pval[ix],"bonferroni",n=max(length(unique(candidate_genes)),length(ix)))
  }
  csv(primary,"primary_all_genes.csv",out)
  csv(primary[primary$exposure=="PPL",,drop=FALSE],"PPL_primary.csv",out)
  csv(do.call(rbind,diagnostics),"diagnostics_all_genes.csv",out)
  sens <- Filter(function(z) !is.null(z)&&nrow(z)>0,sensitivity)
  if(length(sens)) csv(do.call(rbind,sens),"sensitivity_estimators.csv",out)
  list(primary=primary, diagnostics=do.call(rbind,diagnostics), output=out)
}

# 默认读取有明确来源的磁盘缓存，而非依赖可能被改写的全局对象。
cache_files <- list.files(SRC,pattern="^mr_input_res.*[.]Rdata$",full.names=TRUE,ignore.case=TRUE)
if(!length(cache_files)) stop("No MR cache found.")
cache_results <- list()
for(f in cache_files) {
  e <- read_env(f)
  if(!exists("harmonised_dat",e,inherits=FALSE)) next
  h <- e$harmonised_dat
  label <- paste0(tools::file_path_sans_ext(basename(f)),"_",paste(unique(h$id.outcome),collapse="_"))
  cache_results[[basename(f)]] <- analyse_mr(h,label)
}
# 如果确实要分析当前会话的新对象，可在核对 id.outcome 后手动运行下面一行。
# session_result <- analyse_mr(harmonised_dat,"verified_current_session")

# 核对 PPL 两个上游 SNP 在每个结局缓存中如何丢失。
tracking <- list()
for(f in cache_files) {
  e <- read_env(f)
  if(!exists("harmonised_dat",e,inherits=FALSE)) next
  h <- e$harmonised_dat
  p <- exposure_master[exposure_master$exposure=="PPL",,drop=FALSE]
  p$cache <- basename(f)
  p$outcome_id <- paste(unique(h$id.outcome),collapse=";")
  p$present_in_outcome <- if(exists("outcome_dat",e,inherits=FALSE)) p$SNP %in% e$outcome_dat$SNP else NA
  hit <- match(p$SNP,h$SNP[h$exposure=="PPL"])
  p$present_in_harmonised <- !is.na(hit)
  hp <- h[h$exposure=="PPL",,drop=FALSE]
  p$harmonisation_keep <- hp$mr_keep[hit]
  tracking[[basename(f)]] <- p
}
if(length(tracking)) csv(do.call(rbind,tracking),"PPL_instrument_tracking.csv")
writeLines(capture.output(sessionInfo()),file.path(RUN,"sessionInfo.txt"))
writeLines(c("LOCAL DIAGNOSTICS ONLY. No coloc result was computed by this script.",
 "Cached instruments are not re-clumped and cis annotation is not verified here.",
 "NA diagnostics indicate non-estimability or failure, never a negative test.",
 "One cache cannot establish reproducibility across four cohorts."),file.path(RUN,"analysis_scope.txt"))
print(lapply(cache_results,function(z) z$primary[z$primary$exposure=="PPL",]))
message("Results written to: ",RUN)

