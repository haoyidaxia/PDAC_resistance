# Engineering validation only. Synthetic coloc fixtures are NOT PDAC results.
root <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_revision_20261020"
invisible(Sys.setlocale("LC_ALL","English_United States.utf8"))
.libPaths(c(file.path(root,"R_library"),"C:/Users/19104/AppData/Local/R/win-library/4.5",.libPaths()))
for(f in list.files(root,pattern="[.]R$",full.names=TRUE)) parse(f,encoding="UTF-8")
suppressMessages(source(file.path(root,"01_MR_diagnostics.R"),encoding="UTF-8"))
a <- cache_results[[1]]$primary
old <- read_env(file.path(SRC,"mr_input_res.Rdata"))$mr_res
compare <- merge(a,old,by=c("id.exposure","id.outcome","method"),suffixes=c(".new",".old"))
stopifnot(nrow(compare)==48,max(abs(compare$b.new-compare$b.old))<1e-10,
          max(abs(compare$pval.new-compare$pval.old))<1e-10)
ppl <- a[a$exposure=="PPL",]
stopifnot(ppl$nsnp==1,abs(ppl$BH_within_outcome-0.5312629)<1e-6)
d <- cache_results[[1]]$diagnostics
stopifnot(all(is.na(d$egger_pval[d$nsnp<3])),all(is.na(d$Q_pval[d$nsnp<2])))
qa <- file.path(root,"validation_synthetic_NOT_PDAC_RESULTS")
dir.create(qa,showWarnings=FALSE)
input <- file.path(qa,"coloc_inputs_fixture")
dir.create(input,showWarnings=FALSE)
data("coloc_test_data",package="coloc")
make <- function(d) data.frame(SNP=d$snp,chr=16,pos=5000000+d$position,
 effect_allele="A",other_allele="G",beta=d$beta,se=sqrt(d$varbeta),
 pval=2*pnorm(-abs(d$beta/sqrt(d$varbeta))),eaf=d$MAF,N=d$N)
write.csv(make(coloc_test_data$D1),file.path(input,"ex.csv"),row.names=FALSE)
write.csv(make(coloc_test_data$D2),file.path(input,"out.csv"),row.names=FALSE)
write.csv(data.frame(chr=16,start=5000000,end=5001000),file.path(input,"region.csv"),row.names=FALSE)
m <- data.frame(id=c("SYNTHETIC_EX","SYNTHETIC_OUT"),role=c("exposure","outcome"),file=c("ex.csv","out.csv"),
 build="GRCh37",build_verified=TRUE,dense_unfiltered_verified=TRUE,source="coloc package fixture; not disease data",
 tissue_or_phenotype="SYNTHETIC",ancestry="SYNTHETIC",effect_scale=c("synthetic_continuous","logOR"),
 N=1000,ncase=c(NA,500),ncontrol=c(NA,500),sdY=c(1.1,NA),sdY_mode=c("known","REVIEW"))
write.csv(m,file.path(input,"metadata_review.csv"),row.names=FALSE)
code <- readLines(file.path(root,"04_run_coloc.R"),encoding="UTF-8",warn=FALSE)
code[grep('^ROOT <-',code)] <- paste0('ROOT <- "',qa,'"')
e <- new.env(parent=globalenv())
suppressMessages(eval(parse(text=code),envir=e))
s <- read.csv(file.path(e$COL,"coloc_summary_all_priors.csv"))
stopifnot(nrow(s)==3,all(is.finite(s$PP.H4.abf)),all(s$nsnps==500))
# 阻止未确认覆盖的数据产生结论。
bad <- m[1,,drop=FALSE];bad$dense_unfiltered_verified<-FALSE
stopifnot(inherits(try(e$read_region(bad),silent=TRUE),"try-error"))
writeLines(c("PASS: All scripts parse.","PASS: All 48 cached primary estimates match original b and p values.",
 "PASS: One-SNP PPL diagnostics are marked non-estimable; BH=0.5312629.",
 "PASS: Coloc pipeline executes for 500 synthetic variants and three priors.",
 "PASS: Unverified dense coverage rejected.",
 "NOT TESTED LIVE: OpenGWAS acquisition in scripts 02, 03, 05 (no JWT in execution session).",
 "NO REAL PPL COLOCALIZATION RESULT WAS GENERATED.",paste("Verified local diagnostics:",RUN)),file.path(root,"VALIDATION.txt"))
cat("VALIDATION PASSED\n")
