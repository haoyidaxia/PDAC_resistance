# 已下载数据的离线复现入口：可在 RStudio 逐行运行，不需要 token。
# 不要重新运行原 MR.R；以下代码不会修改 meta 内的原始文件。
ROOT <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_actual_20261020"
Sys.setlocale("LC_ALL","English_United States.utf8")
OLD <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_revision_20261020"
.libPaths(c(file.path(OLD,"R_library"),"C:/Users/19104/AppData/Local/R/win-library/4.5",.libPaths()))
# 定义敏感性分析函数，并复算原始缓存（单独的新输出目录）。
code <- readLines(file.path(OLD,"01_MR_diagnostics.R"),warn=FALSE,encoding="UTF-8")
code <- gsub(OLD,ROOT,code,fixed=TRUE)
eval(parse(text=code),envir=.GlobalEnv)
# 本次已成功获取的四队列缓存，免联网重跑。
CACHE <- file.path(ROOT,"refresh_8e649465ba")
OFFLINE <- tempfile(pattern="offline_reproduction_",tmpdir=ROOT)
dir.create(OFFLINE)
primary <- list()
for(id in c("bbj-a-140","ebi-a-GCST90018673","ebi-a-GCST90018893","ieu-a-822")) {
  cache <- new.env()
  load(file.path(CACHE,paste0("mr_input_",id,".Rdata")),envir=cache)
  result <- analyse_mr(cache$harmonised_dat,id,OFFLINE)
  primary[[id]] <- result$primary
}
all_primary <- do.call(rbind,primary)
all_primary$BH_across_retrieved_gene_outcome_pairs <- p.adjust(all_primary$pval,"BH")
write.csv(all_primary,file.path(OFFLINE,"all_primary_across_outcomes.csv"),row.names=FALSE)
# 共定位与 PPL 公开数据交叉验证；输出覆盖本次生成的派生结果，原数据保持只读。
source(file.path(ROOT,"run_public_PPL.R"),encoding="UTF-8")
source(file.path(ROOT,"run_remaining_coloc.R"),encoding="UTF-8")
source(file.path(ROOT,"verify_public_results.R"),encoding="UTF-8")
source(file.path(ROOT,"plot_PPL_results.R"),encoding="UTF-8")
message("离线复现完成。MR 新输出：",OFFLINE)
