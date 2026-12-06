ROOT <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_actual_20261020"
OLD <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_revision_20261020"
.libPaths(c(file.path(OLD,"R_library"),"C:/Users/19104/AppData/Local/R/win-library/4.5",.libPaths()))
library(data.table)
library(coloc)
OUT <- file.path(ROOT,"public_results")
e <- fread(file.path(ROOT,"regional_data/PPL_eqtlgen_GRCh37_GRCh38.csv"))
pair <- function(a,b) paste(pmin(a,b),pmax(a,b),sep="/")
e[,key:=paste(pos38,pair(effect_allele,other_allele),sep=":")]
rows <- list()
aliases <- list()
warning_log <- character()
lse <- function(x) { m<-max(x); m+log(sum(exp(x-m))) }
for(id in c("GCST90018673","GCST90018893")) {
  z <- fread(file.path(OUT,paste0(id,"_coloc_matched_all.tsv")))
  # Independently reproduce Wakefield ABFs and five-hypothesis posterior.
  lbf <- function(b,se,W) {
    r<-W/(W+se^2); 0.5*(log1p(-r)+r*(b/se)^2)
  }
  x<-lbf(z$beta.eqtl,z$se,0.15^2)
  y<-lbf(z$beta.gwas,z$standard_error,0.2^2)
  sx<-lse(x);sy<-lse(y);sxy<-lse(x+y)
  h3<-log(1e-4)+log(1e-4)+sx+sy+log1p(-exp(sxy-sx-sy))
  logs<-c(0,log(1e-4)+sx,log(1e-4)+sy,h3,log(1e-5)+sxy)
  pp<-exp(logs-lse(logs))
  fit<-readRDS(file.path(OUT,paste0(id,"_coloc_default.rds")))
  delta<-max(abs(pp-as.numeric(fit$summary[2:6])))
  stopifnot(delta<1e-10)
  gw<-fread(file.path(ROOT,"regional_data",paste0(id,"_GRCh38_16_3800000_6100000.tsv")))
  gw[,key:=paste(base_pair_location,pair(effect_allele,other_allele),sep=":")]
  full<-merge(e,gw,by="key",suffixes=c(".eqtl",".gwas"))
  full<-full[is.finite(beta.gwas)&is.finite(standard_error)&standard_error>0]
  afit<-withCallingHandlers(coloc.abf(
    list(beta=full$beta.eqtl,varbeta=full$se^2,type="quant",sdY=1,snp=full$key),
    list(beta=full$beta.gwas,varbeta=full$standard_error^2,type="cc",snp=full$key)),
    warning=function(w) { warning_log<<-c(warning_log,paste(id,conditionMessage(w)));invokeRestart("muffleWarning") })
  aliases[[id]]<-data.frame(id=id,matching="position_and_alleles_including_rsid_aliases",
                            as.list(afit$summary),check.names=FALSE)
  fwrite(full[rsid.eqtl!=rsid.gwas],file.path(OUT,paste0(id,"_rsid_alias_audit.csv")))
  lead_e<-e$key[which.max(abs(e$beta/e$se))]
  # Restrict the GWAS coverage check to the mapped eQTL span.
  g<-gw[base_pair_location>=min(e$pos38)&base_pair_location<=max(e$pos38)]
  lead_g<-g$key[which.max(abs(g$beta/g$standard_error))]
  rows[[id]]<-data.frame(id=id,independent_posterior_max_error=delta,
    min_GWAS_p_from_z=2*pnorm(-max(abs(z$beta.gwas/z$standard_error))),
    top_eqtl_in_primary_shared=lead_e %in% z$key,top_gwas_in_primary_shared=lead_g %in% z$key,
    top_eqtl_key=lead_e,top_gwas_key=lead_g,
    eqtl_min37=min(e$pos37),eqtl_max37=max(e$pos37),
    shared_min38=min(z$pos38),shared_max38=max(z$pos38))
}
fwrite(rbindlist(rows),file.path(OUT,"independent_validation_and_peak_coverage.csv"))
fwrite(rbindlist(aliases),file.path(OUT,"PPL_coloc_rsid_alias_sensitivity.csv"))
writeLines(warning_log,file.path(OUT,"coloc_low_signal_warnings.txt"))
print(rbindlist(rows))
print(rbindlist(aliases))
