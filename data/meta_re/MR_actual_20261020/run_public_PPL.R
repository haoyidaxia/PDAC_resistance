# 可在 RStudio 逐行运行；仅读取原 MR 缓存。无需 OpenGWAS token。
ROOT <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_actual_20261020"
OLD <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_revision_20261020"
.libPaths(c(file.path(OLD,"R_library"),"C:/Users/19104/AppData/Local/R/win-library/4.5",.libPaths()))
library(data.table)
library(coloc)
library(TwoSampleMR)
OUT <- file.path(ROOT,"public_results")
dir.create(OUT,showWarnings=FALSE)
ex <- fread(file.path(ROOT,"regional_data/PPL_eqtlgen_GRCh37_GRCh38.csv"))
stopifnot(nrow(ex)==9769,all(ex$mapping_status=="unique"),all(ex$strand38=="+"))
pair <- function(a,b) paste(pmin(a,b),pmax(a,b),sep="/")
ex[,pair:=pair(effect_allele,other_allele)]
ex[,key:=paste(pos38,pair,sep=":")]
stopifnot(!anyDuplicated(ex$key),all(ex$se>0),all(is.finite(ex$beta)))
env <- new.env()
load("D:/study/bioinformatics/resource/PDAC_resis/data/meta/exposure_dat2.Rdata",env)
iv <- env$exposure_dat[env$exposure_dat$exposure=="PPL",]
stopifnot(nrow(iv)==2)
summary_rows <- list()
qc_rows <- list()
mr_rows <- list()
q_rows <- list()
loo_rows <- list()
flow_rows <- list()
for(id in c("GCST90018673","GCST90018893")) {
  gw <- fread(file.path(ROOT,"regional_data",paste0(id,"_GRCh38_16_3800000_6100000.tsv")))
  gw[,pair:=pair(effect_allele,other_allele)]
  gw[,key:=paste(base_pair_location,pair,sep=":")]
  if(anyDuplicated(gw$key)) stop("Duplicate variant in GWAS: ",id)
  z <- merge(ex,gw,by="key",suffixes=c(".eqtl",".gwas"))
  # 只保留坐标、双等位变异及 rsID 一致的记录；不按 p 值或 LD 筛选。
  qc_rows[[id]] <- data.frame(id=id,n_eqtl=nrow(ex),n_gwas=nrow(gw),
    n_position_allele_match=nrow(z),n_rsid_disagree=sum(z$rsid.eqtl!=z$rsid.gwas,na.rm=TRUE))
  z <- z[rsid.eqtl==rsid.gwas & is.finite(beta.gwas) &
           is.finite(standard_error) & standard_error>0]
  stopifnot(nrow(z)>100, !anyDuplicated(z$key))
  fwrite(z,file.path(OUT,paste0(id,"_coloc_matched_all.tsv")),sep="\t")
  # eQTLGen 发布的是由 Z、AF、逐关联 N 重建的标准化效应，主分析 sdY=1。
  # sdY=0.8/1.2 仅为效应先验尺度敏感性分析，不表示测量到了这些标准差。
  for(window in c(1000000,500000)) {
    zz <- z[abs(pos37-4971625)<=window]
    for(sdy in c(1,0.8,1.2)) {
      d1 <- list(beta=zz$beta.eqtl,varbeta=zz$se^2,type="quant",
                 sdY=sdy,snp=zz$key,position=zz$pos38)
      d2 <- list(beta=zz$beta.gwas,varbeta=zz$standard_error^2,type="cc",
                 snp=zz$key,position=zz$pos38)
      for(p12 in c(1e-6,1e-5,1e-4)) {
        fit <- coloc.abf(d1,d2,p1=1e-4,p2=1e-4,p12=p12)
        row <- data.frame(id=id,window_bp=window,sdY=sdy,p1=1e-4,p2=1e-4,p12=p12,
                          as.list(fit$summary),check.names=FALSE)
        summary_rows[[length(summary_rows)+1]] <- row
        if(window==1000000 && sdy==1 && p12==1e-5) {
          fwrite(fit$results,file.path(OUT,paste0(id,"_coloc_per_variant.tsv")),sep="\t")
          saveRDS(fit,file.path(OUT,paste0(id,"_coloc_default.rds")))
        }
      }
    }
  }
  # MR 使用原 MR.R 已选择的两个 IV，未用密集区域 SNP 替换 IV。
  oi <- as.data.frame(gw[rsid %in% iv$SNP])
  oi$trait <- id
  od <- format_data(oi,type="outcome",snp_col="rsid",beta_col="beta",
    se_col="standard_error",effect_allele_col="effect_allele",other_allele_col="other_allele",
    eaf_col="effect_allele_frequency",pval_col="p_value",phenotype_col="trait")
  od$id.outcome <- paste0("ebi-a-",id)
  h <- harmonise_data(iv,od,action=2)
  fwrite(h,file.path(OUT,paste0(id,"_PPL_harmonised.tsv")),sep="\t")
  h <- h[h$mr_keep,]
  stopifnot(nrow(h)>0)
  method <- if(nrow(h)==1) "mr_wald_ratio" else "mr_ivw"
  ans <- generate_odds_ratios(mr(h,method_list=method))
  mr_rows[[id]] <- ans
  flow_rows[[id]] <- data.frame(id=id,selected=nrow(iv),returned=nrow(oi),
    kept=nrow(h),egger_status=if(nrow(h)<3) "NOT_ESTIMABLE_fewer_than_3_IVs" else "estimable")
  if(nrow(h)>=2) {
    q_rows[[id]] <- mr_heterogeneity(h,method_list="mr_ivw")
    for(j in seq_len(nrow(h))) {
      hj <- h[-j,]
      m <- if(nrow(hj)==1) "mr_wald_ratio" else "mr_ivw"
      a <- generate_odds_ratios(mr(hj,method_list=m))
      a$removed_SNP <- h$SNP[j]
      a$interpretation <- "Two-IV deletion leaves one Wald ratio; descriptive only"
      loo_rows[[length(loo_rows)+1]] <- a
    }
  }
}
fwrite(rbindlist(summary_rows),file.path(OUT,"PPL_coloc_prior_window_scale_sensitivity.csv"))
fwrite(rbindlist(qc_rows),file.path(OUT,"PPL_coloc_matching_QC.csv"))
fwrite(rbindlist(mr_rows),file.path(OUT,"PPL_MR_public_cohorts.csv"))
fwrite(rbindlist(flow_rows),file.path(OUT,"PPL_MR_instrument_flow.csv"))
if(length(q_rows)) fwrite(rbindlist(q_rows),file.path(OUT,"PPL_Cochran_Q.csv"))
if(length(loo_rows)) fwrite(rbindlist(loo_rows),file.path(OUT,"PPL_leave_one_out.csv"))
writeLines(capture.output(sessionInfo()),file.path(OUT,"sessionInfo.txt"))
print(rbindlist(summary_rows)[window_bp==1000000 & sdY==1 & p12==1e-5])
print(rbindlist(mr_rows))
