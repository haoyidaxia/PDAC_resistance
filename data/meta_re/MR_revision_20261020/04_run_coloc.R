# 04_run_coloc.R
# 先运行 03；在其生成的 metadata_review.csv 中完成来源核对。
# 此脚本在数据不满足条件时明确停止，绝不输出伪造的 PP.H4。
ROOT <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_revision_20261020"
user_lib <- "C:/Users/19104/AppData/Local/R/win-library/4.5"
if(dir.exists(user_lib)) .libPaths(unique(c(.libPaths(),user_lib)))
# 包安装也仅写入新的目录，不修改你现有 R 包。
local_lib <- file.path(ROOT,"R_library")
if(dir.exists(local_lib)) .libPaths(c(local_lib,.libPaths()))
# 如缺少 coloc，手动运行下列三行一次：
# dir.create(local_lib,recursive=TRUE,showWarnings=FALSE)
# install.packages("coloc",lib=local_lib,repos="https://cloud.r-project.org")
# .libPaths(c(local_lib,.libPaths()))
if(!requireNamespace("coloc",quietly=TRUE)) stop("Install coloc using the three lines above.")
# 默认选择最近一次准备目录；也可把 INPUT_DIR 明确设为你已核对的目录。
input_dirs <- list.dirs(ROOT,recursive=FALSE,full.names=TRUE)
input_dirs <- input_dirs[grepl("^coloc_inputs_",basename(input_dirs))]
if(!length(input_dirs)) stop("Run 03_prepare_coloc.R first, or set INPUT_DIR to a prepared folder.")
INPUT_DIR <- input_dirs[which.max(file.info(input_dirs)$mtime)]
m <- read.csv(file.path(INPUT_DIR,"metadata_review.csv"),stringsAsFactors=FALSE)
r <- read.csv(file.path(INPUT_DIR,"region.csv"),stringsAsFactors=FALSE)
COL <- tempfile(pattern="coloc_results_",tmpdir=ROOT)
dir.create(COL,recursive=TRUE)
write.csv(m,file.path(COL,"metadata_used.csv"),row.names=FALSE)

# 所有 SNP 均保留，不按 p 值、MAF 阈值或 LD clumping 筛选。
read_region <- function(info) {
  if(nrow(info)!=1 || !isTRUE(info$build_verified) || !isTRUE(info$dense_unfiltered_verified))
    stop("Build and dense unfiltered coverage must be verified for ",info$id)
  if(info$build!="GRCh37") stop("Coordinate build mismatch")
  x <- read.csv(file.path(INPUT_DIR,info$file),stringsAsFactors=FALSE)
  req <- c("SNP","chr","pos","effect_allele","other_allele","beta","se","pval","eaf","N")
  if(!all(req %in% names(x))) stop("Missing columns: ",paste(setdiff(req,names(x)),collapse=","))
  if(anyNA(x$SNP)||any(!nzchar(x$SNP))||anyDuplicated(x$SNP)) stop("Invalid/duplicate SNP IDs")
  if(anyNA(x$chr)||anyNA(x$pos)||any(as.character(x$chr)!=as.character(r$chr))||any(x$pos<r$start|x$pos>r$end)) stop("Region mismatch")
  if(any(!is.finite(x$beta)|!is.finite(x$se)|x$se<=0)) stop("Invalid beta/se; review source QC")
  # ABF 使用 beta^2，正负方向不影响证据；保留回文 SNP，但核对同一双等位变异。
  x$effect_allele <- toupper(x$effect_allele)
  x$other_allele <- toupper(x$other_allele)
  if(anyNA(x$effect_allele)||anyNA(x$other_allele)) stop("Missing alleles")
  x
}
allele_pair <- function(a,b) paste(pmin(a,b),pmax(a,b),sep="/")
complement <- function(a) chartr("ACGT","TGCA",a)
ex <- m[m$role=="exposure",,drop=FALSE]
if(nrow(ex)!=1) stop("Exactly one expression dataset is required")
x <- read_region(ex)
# 保守的操作性防错阈值；100 SNP 不是公认充分条件，仍需密集覆盖和原始来源核验。
if(nrow(x)<100) stop("Sparse expression dataset. Obtain full unfiltered regional summary statistics.")
if(!is.finite(ex$sdY) && ex$sdY_mode=="known") stop("known sdY requires a documented positive sdY")
results <- list(); statuses <- list()
for(i in which(m$role=="outcome")) {
  oi <- m[i,,drop=FALSE]
  id <- oi$id
  result <- tryCatch({
    if(oi$effect_scale!="logOR") stop("Confirm outcome effect_scale=logOR; convert OR to logOR upstream if necessary")
    y <- read_region(oi)
    z <- merge(x,y,by="SNP",suffixes=c(".x",".y"),sort=TRUE)
    if(any(z$pos.x!=z$pos.y)) stop("Position discordance for shared SNPs")
    same <- allele_pair(z$effect_allele.x,z$other_allele.x)==allele_pair(z$effect_allele.y,z$other_allele.y)
    # 仅单碱基才做链互补；indel 不进行不可靠的逐字符翻转。
    snv <- nchar(z$effect_allele.x)==1 & nchar(z$other_allele.x)==1 & nchar(z$effect_allele.y)==1 & nchar(z$other_allele.y)==1
    comp <- snv & allele_pair(complement(z$effect_allele.x),complement(z$other_allele.x))==allele_pair(z$effect_allele.y,z$other_allele.y)
    if(any(!same & !comp)) stop("Allele discordance: resolve variants before coloc")
    if(nrow(z)<100) stop("Too few shared SNPs; sparse regional coverage")
    cov <- data.frame(id=id,n_exposure=nrow(x),n_outcome=nrow(y),n_shared=nrow(z),
      fraction_exposure=nrow(z)/nrow(x),fraction_outcome=nrow(z)/nrow(y),
      min_pos=min(z$pos.x),max_pos=max(z$pos.x),min_p_exposure=min(z$pval.x,na.rm=TRUE),
      min_p_outcome=min(z$pval.y,na.rm=TRUE))
    write.csv(cov,file.path(COL,paste0(id,"_coverage.csv")),row.names=FALSE)
    # 任一来源最强信号在交集中缺失时停止，防止仅凭不完整区域给出高 PP.H4。
    if(!x$SNP[which.max(abs(x$beta/x$se))] %in% z$SNP ||
       !y$SNP[which.max(abs(y$beta/y$se))] %in% z$SNP) stop("Lead signal missing from shared SNP set")
    d1 <- list(snp=z$SNP,position=z$pos.x,beta=z$beta.x,varbeta=z$se.x^2,type="quant")
    if(ex$sdY_mode=="known") {
      if(!is.finite(ex$sdY)||ex$sdY<=0) stop("Invalid sdY")
      d1$sdY <- ex$sdY
    } else if(ex$sdY_mode=="estimate") {
      if(!is.finite(ex$N)||ex$N<=0) stop("Supply documented exposure N")
      if(any(!is.finite(z$eaf.x)|z$eaf.x<=0|z$eaf.x>=1)) stop("Invalid exposure allele frequencies for sdY estimation")
      observed_n <- z$N.x[is.finite(z$N.x)&z$N.x>0]
      if(length(observed_n) && max(abs(observed_n/ex$N-1))>0.1)
        stop("Exposure SNP N varies >10% around stated N. Supply validated sdY instead of scalar-N estimation.")
      d1$N <- ex$N; d1$MAF <- pmin(z$eaf.x,1-z$eaf.x)
    } else stop("Set exposure sdY_mode to known or estimate using documented scale information")
    d2 <- list(snp=z$SNP,position=z$pos.y,beta=z$beta.y,varbeta=z$se.y^2,type="cc")
    # beta/SE 路径的二分类 ABF 不强制要求 N/s；有真实样本量时补充，用于透明报告。
    if(is.finite(oi$ncase)&&is.finite(oi$ncontrol)&&oi$ncase>0&&oi$ncontrol>0) {
      d2$N<-oi$ncase+oi$ncontrol;d2$s<-oi$ncase/d2$N
    }
    coloc::check_dataset(d1); coloc::check_dataset(d2)
    saveRDS(list(dataset1=d1,dataset2=d2),file.path(COL,paste0(id,"_coloc_input.rds")))
    write.csv(z,file.path(COL,paste0(id,"_shared_variants.csv")),row.names=FALSE)
    # 固定 p1/p2，报告三个 p12 下 H0-H4，避免只挑有利先验。
    ans <- lapply(c(1e-6,1e-5,1e-4),function(prior) {
      fit <- coloc::coloc.abf(d1,d2,p1=1e-4,p2=1e-4,p12=prior)
      saveRDS(fit,file.path(COL,paste0(id,"_p12_",prior,".rds")))
      if(prior==1e-5) write.csv(fit$results,file.path(COL,paste0(id,"_SNP_posteriors.csv")),row.names=FALSE)
      data.frame(id=id,p1=1e-4,p2=1e-4,p12=prior,t(fit$summary),check.names=FALSE)
    })
    # 区域关联图，保留两个性状各自所有 SNP，颜色标记参与 coloc 的共同变异。
    pdf(file.path(COL,paste0(id,"_regional_associations.pdf")),width=9,height=6)
    par(mfrow=c(2,1),mar=c(4,4,3,1))
    for(v in list(x,y)) {
      # -log10(2*pnorm(-abs(z))) 的稳定写法，避免极小 p 下溢。
      logp <- -(log(2)+pnorm(abs(v$beta/v$se),lower.tail=FALSE,log.p=TRUE))/log(10)
      plot(v$pos/1e6,logp,pch=16,cex=0.45,col=ifelse(v$SNP %in% z$SNP,"#2166AC","grey70"),
        xlab="Chromosome 16 position (Mb, GRCh37)",ylab="-log10(P)",main=if(identical(v,x)) "PPL expression" else id)
    }
    dev.off()
    do.call(rbind,ans)
  },error=function(e) {
    statuses[[id]] <<- data.frame(id=id,status="NOT_COMPLETED",reason=conditionMessage(e))
    NULL
  })
  if(!is.null(result)) {
    results[[id]] <- result
    statuses[[id]] <- data.frame(id=id,status="COMPUTED_REQUIRES_INTERPRETATION",reason="Single-causal-variant model; check regional plots and prior sensitivity")
  }
}
write.csv(do.call(rbind,statuses),file.path(COL,"coloc_status.csv"),row.names=FALSE)
if(length(results)) write.csv(do.call(rbind,results),file.path(COL,"coloc_summary_all_priors.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(COL,"sessionInfo.txt"))
message("Coloc output: ",COL)
# PP.H4 高表示在模型和先验下支持共享信号，不证明表达介导疾病，也不排除所有水平多效性。
# PP.H4 低且 H0/H1/H2 高通常是证据不足；H3 高才支持两个不同信号。
# 若存在多个独立信号，应使用 coloc.susie 和每项研究祖源匹配且等位基因对齐的 LD 矩阵。

