# 02_refresh_outcomes.R
# 接续 01_MR_diagnostics.R。网络步骤需要你已有的 OpenGWAS JWT。
# 不在代码中保存或打印 token。不要向聊天窗口提供 token。
ROOT <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_revision_20261020"
if(!exists("analyse_mr")) source(file.path(ROOT,"01_MR_diagnostics.R"),encoding="UTF-8")
if(!requireNamespace("ieugwasr",quietly=TRUE)) stop("Install ieugwasr first.")
if(!nzchar(ieugwasr::get_opengwas_jwt())) stop("OPENGWAS_JWT is not configured in this R session. Configure locally and restart R.")
NET <- tempfile(pattern="refresh_",tmpdir=ROOT)
dir.create(NET,recursive=TRUE)
OUTCOMES <- c("bbj-a-140","ebi-a-GCST90018673","ebi-a-GCST90018893","ieu-a-822")
# 元数据存档，用于核对病例/对照数、祖源、组织、单位、原始论文及队列重叠。
meta <- ieugwasr::gwasinfo(c("eqtl-a-ENSG00000118898",OUTCOMES))
saveRDS(meta,file.path(NET,"dataset_metadata.rds"))
writeLines(capture.output(print(meta,width=Inf)),file.path(NET,"dataset_metadata.txt"))
# 每个队列始终从完整 exposure_master 开始，不能沿用上个队列已经删过 SNP 的暴露表。
# 默认 exact SNP only；欧洲代理 LD 不能不加判断用于 BBJ。
refreshed <- list(); fetch_status <- list()
for(o in OUTCOMES) {
  fetched <- tryCatch(TwoSampleMR::extract_outcome_data(
    snps=unique(exposure_master$SNP), outcomes=o, proxies=FALSE),error=function(e)e)
  if(inherits(fetched,"error")) {
    fetch_status[[o]] <- data.frame(id=o,status="FAILED",detail=conditionMessage(fetched))
    next
  }
  if(is.null(fetched)||!nrow(fetched)) {
    fetch_status[[o]] <- data.frame(id=o,status="NO_DATA",detail="No exact SNP returned")
    next
  }
  if(!all(as.character(fetched$id.outcome)==o)) stop("Outcome cache identity mismatch: ",o)
  outcome_dat <- fetched
  exposure_dat <- exposure_master
  harmonised_dat <- TwoSampleMR::harmonise_data(exposure_dat,outcome_dat,action=2)
  save(exposure_dat,outcome_dat,harmonised_dat,file=file.path(NET,paste0("mr_input_",o,".Rdata")))
  # 全基因诊断继续以原已 clump 的 IV 集为基础；并不声称重新验证了 cis/LD。
  refreshed[[o]] <- analyse_mr(harmonised_dat,paste0(o,"_exact_SNP"),NET)
  p <- exposure_master[exposure_master$exposure=="PPL",,drop=FALSE]
  p$present_in_outcome <- p$SNP %in% outcome_dat$SNP
  z <- harmonised_dat[harmonised_dat$exposure=="PPL",,drop=FALSE]
  p$mr_keep <- z$mr_keep[match(p$SNP,z$SNP)]
  csv(p,paste0(o,"_PPL_SNP_flow.csv"),NET)
  fetch_status[[o]] <- data.frame(id=o,status="DONE",detail=paste(nrow(outcome_dat),"outcome SNP rows"))
}
csv(do.call(rbind,fetch_status),"fetch_status.csv",NET)
if(length(refreshed)) {
  all_primary <- do.call(rbind,lapply(refreshed,function(z) z$primary))
  all_primary$BH_across_retrieved_gene_outcome_pairs <- p.adjust(all_primary$pval,"BH")
  all_primary$Bonferroni_across_retrieved_gene_outcome_pairs <- p.adjust(all_primary$pval,"bonferroni")
  csv(all_primary,"all_primary_across_outcomes.csv",NET)
  ppl <- all_primary[all_primary$exposure=="PPL",,drop=FALSE]
  csv(ppl,"PPL_all_outcomes.csv",NET)
  if(nrow(ppl)) {
    pp <- ggplot2::ggplot(ppl,ggplot2::aes(x=b,y=id.outcome))+
      ggplot2::geom_vline(xintercept=0,linetype=2)+
      ggplot2::geom_segment(ggplot2::aes(x=b-1.96*se,xend=b+1.96*se,yend=id.outcome))+
      ggplot2::geom_point()+ggplot2::theme_bw()+
      ggplot2::labs(x="PPL MR log odds ratio (95% CI)",y=NULL,
        subtitle="All returned datasets; independence and ancestry require source verification")
    ggplot2::ggsave(file.path(NET,"PPL_all_outcomes.pdf"),pp,width=8,height=4)
  }
}
# 不合并为 meta-analysis，除非已确认这些 GWAS 的病例/对照没有重叠。
writeLines(capture.output(sessionInfo()),file.path(NET,"sessionInfo.txt"))
message("Refreshed results: ",NET)
