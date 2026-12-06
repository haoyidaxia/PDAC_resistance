# 05_rebuild_cis_instruments.R
# 推荐的正式重分析分支：01 -> 05 -> 02（同一会话）-> 03 -> 04。
# 01 先审核旧数据；05 明确按 GRCh37 基因边界 +/-1 Mb 与 LD 参数重建暴露 IV。
# 此步骤需要联网和 JWT；只保存新文件。不会覆盖原 exposure_dat2.Rdata。
ROOT <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_revision_20261020"
if(!exists("analyse_mr")) source(file.path(ROOT,"01_MR_diagnostics.R"),encoding="UTF-8")
for(p in c("AnnotationDbi","org.Hs.eg.db","jsonlite","ieugwasr"))
  if(!requireNamespace(p,quietly=TRUE)) stop("Install package: ",p)
if(!nzchar(ieugwasr::get_opengwas_jwt())) stop("Configure OPENGWAS_JWT locally first.")
CIS <- tempfile(pattern="cis_rebuild_",tmpdir=ROOT)
dir.create(CIS,recursive=TRUE)
map <- AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db,
  keys=unique(candidate_genes),keytype="SYMBOL",columns="ENSEMBL")
map <- unique(map[!is.na(map$ENSEMBL),c("SYMBOL","ENSEMBL")])
csv(map,"gene_mapping_all_candidates.csv",CIS)
# 所有映射保留；如果存在一对多，主结果按 Ensembl 暴露计数，并在补充表交代。
rebuilt <- list(); rebuild_status <- list(); coords <- list()
for(j in seq_len(nrow(map))) {
  symbol <- map$SYMBOL[j]; ens <- map$ENSEMBL[j]; id <- paste0("eqtl-a-",ens)
  got <- tryCatch({
    info <- ieugwasr::gwasinfo(id)
    saveRDS(info,file.path(CIS,paste0(id,"_metadata.rds")))
    # 元数据不能确认时停止该基因，避免默认为欧洲或默认为 hg19。
    if(!all(c("population","build") %in% names(info))) stop("Metadata lacks population/build; verify source manually")
    if(!all(toupper(as.character(info$population)) %in% c("EUROPEAN","EUROPEANS","EUR"))) stop("Exposure population is not verified EUR")
    if(!all(toupper(as.character(info$build)) %in% c("HG19","GRCH37","37","GRCH37.P13","HG19/GRCH37"))) stop("Exposure build is not verified GRCh37")
    gene <- jsonlite::fromJSON(paste0("https://grch37.rest.ensembl.org/lookup/id/",ens,"?content-type=application/json"))
    if(gene$assembly_name!="GRCh37") stop("Gene coordinate build mismatch")
    coords[[id]] <- data.frame(SYMBOL=symbol,ENSEMBL=ens,chr=gene$seq_region_name,
                              start=gene$start,end=gene$end,build=gene$assembly_name)
    # 先获取显著但未 clump 的 SNP，再按 cis 区间筛选，最后 clump。
    raw <- TwoSampleMR::extract_instruments(outcomes=id,p1=5e-8,clump=FALSE,force_server=TRUE)
    if(is.null(raw)||!nrow(raw)) stop("No genome-wide significant instruments")
    saveRDS(raw,file.path(CIS,paste0(id,"_unclumped.rds")))
    keep <- as.character(raw$chr.exposure)==as.character(gene$seq_region_name) &
      raw$pos.exposure>=max(1,gene$start-1e6) & raw$pos.exposure<=gene$end+1e6 &
      is.finite(raw$pval.exposure) & raw$pval.exposure<5e-8 &
      is.finite(raw$se.exposure) & raw$se.exposure>0 & is.finite(raw$beta.exposure)
    dat <- raw[which(keep),,drop=FALSE]
    dat$F_statistics <- (dat$beta.exposure/dat$se.exposure)^2
    dat <- dat[which(dat$F_statistics>10),,drop=FALSE]
    if(!nrow(dat)) stop("No eligible cis SNPs")
    n_cis <- nrow(dat)
    dat <- TwoSampleMR::clump_data(dat,clump_kb=10000,clump_r2=0.001,clump_p1=5e-8,pop="EUR")
    if(!nrow(dat)) stop("No SNPs retained by EUR reference LD clumping")
    dat$ENSEMBL <- ens; dat$exposure <- symbol
    csv(dat,paste0(id,"_cis_IVs.csv"),CIS)
    rebuild_status[[id]] <- data.frame(gene=symbol,id=id,status="DONE",n_before_clump=n_cis,n_after_clump=nrow(dat),reason="")
    dat
  },error=function(e) {
    rebuild_status[[id]] <<- data.frame(gene=symbol,id=id,status="NOT_COMPLETED",n_before_clump=NA,n_after_clump=NA,reason=conditionMessage(e))
    NULL
  })
  if(!is.null(got)) rebuilt[[id]] <- got
}
# 未成功映射的候选基因也写出，不能默默丢弃。
csv(data.frame(gene=setdiff(candidate_genes,map$SYMBOL)),"unmapped_candidates.csv",CIS)
csv(do.call(rbind,rebuild_status),"rebuild_status.csv",CIS)
if(length(coords)) csv(do.call(rbind,coords),"gene_coordinates.csv",CIS)
if(!length(rebuilt)) stop("No genes rebuilt. See rebuild_status.csv.")
exposure_master <- as.data.frame(data.table::rbindlist(rebuilt,fill=TRUE))
saveRDS(exposure_master,file.path(CIS,"exposure_master_cis.rds"))
csv(exposure_master,"exposure_master_cis.csv",CIS)
writeLines(capture.output(sessionInfo()),file.path(CIS,"sessionInfo.txt"))
message("New exposure_master is now active. Run 02 in the SAME session. Results: ",CIS)
# 如果换了会话，先运行 01，然后 readRDS() 这个新 exposure_master_cis.rds 赋给 exposure_master，再运行 02。
# 不为了获得 >=3 个 PPL SNP 而放宽 p/LD 阈值；仍不足时如实报告不可估计。

