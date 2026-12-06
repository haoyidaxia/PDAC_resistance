# 03_prepare_coloc.R
# 下载完整 PPL 区域数据，保存待核对清单。此步骤本身不产生共定位结论。
# 可独立运行，不需要先运行原 MR.R。
ROOT <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_revision_20261020"
user_lib <- "C:/Users/19104/AppData/Local/R/win-library/4.5"
if(dir.exists(user_lib)) .libPaths(unique(c(.libPaths(),user_lib)))
for(p in c("ieugwasr","jsonlite","data.table")) if(!requireNamespace(p,quietly=TRUE)) stop("Install package: ",p)
if(!nzchar(ieugwasr::get_opengwas_jwt())) stop("Configure OPENGWAS_JWT locally, then restart R.")
PREP <- tempfile(pattern="coloc_inputs_",tmpdir=ROOT)
dir.create(PREP,recursive=TRUE)
EXP <- "eqtl-a-ENSG00000118898"
OUTCOMES <- c("bbj-a-140","ebi-a-GCST90018673","ebi-a-GCST90018893","ieu-a-822")
ids <- c(EXP,OUTCOMES)
# OpenGWAS 坐标须与 GRCh37 核对；绝不能把 GRCh38 坐标直接传给此查询。
gene_url <- "https://grch37.rest.ensembl.org/lookup/id/ENSG00000118898?content-type=application/json"
gene <- jsonlite::fromJSON(gene_url)
stopifnot(gene$assembly_name=="GRCh37",as.character(gene$seq_region_name)=="16")
saveRDS(gene,file.path(PREP,"PPL_GRCh37_annotation.rds"))
# 与原文 gene region +/- 1 Mb 对应；不要事后围绕显著峰任意缩窄。
region_chr <- as.character(gene$seq_region_name)
region_start <- max(1,gene$start-1000000)
region_end <- gene$end+1000000
write.csv(data.frame(gene="PPL",chr=region_chr,start=region_start,end=region_end,
                    build="GRCh37",source=gene_url),file.path(PREP,"region.csv"),row.names=FALSE)
metadata <- ieugwasr::gwasinfo(ids)
saveRDS(metadata,file.path(PREP,"dataset_metadata.rds"))
writeLines(capture.output(print(metadata,width=Inf)),file.path(PREP,"dataset_metadata.txt"))
# 分成非重叠 100 kb 区间，任何一个请求失败都不保存为完整数据。
starts <- seq(region_start,region_end,by=100000)
chunks <- paste0(region_chr,":",starts,"-",pmin(starts+99999,region_end))
manifest <- data.frame(id=ids,role=c("exposure",rep("outcome",4)),
  file=paste0(ids,"_region.csv"), build="GRCh37",build_verified=FALSE,
  dense_unfiltered_verified=FALSE, source="OpenGWAS regional query; verify upstream release coverage",
  tissue_or_phenotype="REVIEW",ancestry="REVIEW",effect_scale="REVIEW",
  N=NA_real_,ncase=NA_real_,ncontrol=NA_real_,sdY=NA_real_,
  sdY_mode="REVIEW",stringsAsFactors=FALSE)
status <- list()
for(id in ids) {
  res <- tryCatch({
    pieces <- lapply(chunks,function(region) {
      ans <- ieugwasr::associations(variants=region,id=id,proxies=0)
      if(!is.data.frame(ans)) stop("Unexpected API response for ",region)
      ans
    })
    raw <- data.table::rbindlist(pieces,fill=TRUE)
    raw <- as.data.frame(raw)
    if(!nrow(raw)) stop("No regional data returned")
    if("id" %in% names(raw) && !all(raw$id==id)) stop("Dataset ID mismatch")
    saveRDS(raw,file.path(PREP,paste0(id,"_raw.rds")))
    cols <- c("rsid","chr","position","ea","nea","beta","se","p")
    if(!all(cols %in% names(raw))) stop("API schema changed. Inspect raw RDS; missing: ",paste(setdiff(cols,names(raw)),collapse=","))
    getcol <- function(n) if(n %in% names(raw)) raw[[n]] else rep(NA_real_,nrow(raw))
    dat <- data.frame(SNP=raw$rsid,chr=raw$chr,pos=raw$position,
      effect_allele=raw$ea,other_allele=raw$nea,beta=raw$beta,se=raw$se,
      pval=raw$p,eaf=getcol("eaf"),N=getcol("n"),stringsAsFactors=FALSE)
    dat <- unique(dat)
    if(anyDuplicated(dat$SNP)) stop("Repeated SNP IDs with conflicting records; resolve multiallelic variants first")
    if(any(as.character(dat$chr)!=region_chr|dat$pos<region_start|dat$pos>region_end)) stop("Unexpected coordinates")
    write.csv(dat,file.path(PREP,paste0(id,"_region.csv")),row.names=FALSE,na="")
    # 保存非显著 SNP 数，而不是偷偷删掉它们。
    data.frame(id=id,status="DOWNLOADED_NOT_YET_VALIDATED",n=nrow(dat),
      n_p_gt_0.05=sum(dat$pval>0.05,na.rm=TRUE),detail="Review manifest and regional coverage before coloc")
  },error=function(e) data.frame(id=id,status="FAILED",n=NA_integer_,n_p_gt_0.05=NA_integer_,detail=conditionMessage(e)))
  status[[id]] <- res
}
write.csv(manifest,file.path(PREP,"metadata_review.csv"),row.names=FALSE,na="")
write.csv(do.call(rbind,status),file.path(PREP,"download_status.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(PREP,"sessionInfo.txt"))
message("Review metadata_review.csv in: ",PREP)
# 如 API 暴露端只提供显著 eQTL，不能把 dense_unfiltered_verified 改成 TRUE。
# 应从 eQTLGen full cis summary / 原始研究完整区域数据取得同一 PPL 的全部 SNP。
# 本地替代文件同样用以上 10 列格式；修改清单 file/source，保留来源说明。
# sdY_mode 选择 known（提供有来源的 sdY）或 estimate（提供核实的 N、逐 SNP eaf）。
# 不应未经证实就写 sdY=1，也不能把 eaf 当作 MAF 直接输入。

