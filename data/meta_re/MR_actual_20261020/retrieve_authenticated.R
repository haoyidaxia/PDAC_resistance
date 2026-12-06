ROOT <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_actual_20261020"
OLD <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_revision_20261020"
.libPaths(c(file.path(OLD,"R_library"),"C:/Users/19104/AppData/Local/R/win-library/4.5",.libPaths()))
options(timeout=180)
stopifnot(nzchar(Sys.getenv("OPENGWAS_JWT")))
ids <- c("eqtl-a-ENSG00000118898","bbj-a-140","ebi-a-GCST90018673","ebi-a-GCST90018893","ieu-a-822")
m <- ieugwasr::gwasinfo(ids)
saveRDS(m,file.path(ROOT,"study_metadata.rds"))
write.csv(m,file.path(ROOT,"study_metadata.csv"),row.names=FALSE)
for (name in c("01_MR_diagnostics.R","02_refresh_outcomes.R")) {
  code <- readLines(file.path(OLD,name),warn=FALSE)
  code <- gsub(OLD,ROOT,code,fixed=TRUE)
  eval(parse(text=code),envir=.GlobalEnv)
}
for (id in c(ids[1],ids[2],ids[5])) {
  parts <- list()
  for (start in seq(3932508,6010742,by=200000)) {
    path <- file.path(ROOT,"regional_data",paste0(id,"_",start,"_raw.rds"))
    a <- if(file.exists(path)) readRDS(path) else {
      z <- ieugwasr::associations(paste0("16:",start,"-",min(start+199999,6010742)),id,proxies=0)
      saveRDS(z,path); z
    }
    parts[[length(parts)+1]] <- a
  }
  a <- unique(data.table::rbindlist(parts,fill=TRUE))
  data.table::fwrite(a,file.path(ROOT,"regional_data",paste0(id,"_GRCh37_region_raw.csv")))
}
