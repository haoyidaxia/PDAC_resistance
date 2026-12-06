ROOT <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_actual_20261020"
OLD <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_revision_20261020"
.libPaths(c(file.path(OLD,"R_library"),"C:/Users/19104/AppData/Local/R/win-library/4.5",.libPaths()))
library(data.table)
library(coloc)
OUT<-file.path(ROOT,"api_coloc_results")
dir.create(OUT,showWarnings=FALSE)
e<-fread(file.path(ROOT,"regional_data/PPL_eqtlgen_full_GRCh37.csv"))
pair<-function(a,b) paste(pmin(a,b),pmax(a,b),sep="/")
e[,key:=paste(pos37,pair(effect_allele,other_allele),sep=":")]
results<-list();qc<-list();warn<-character()
for(id in c("bbj-a-140","ieu-a-822")) {
  g<-fread(file.path(ROOT,"regional_data",paste0(id,"_GRCh37_region_raw.csv")))
  stopifnot(all(g$id==id),all(g$chr==16),all(g$se>0))
  g[,key:=paste(position,pair(ea,nea),sep=":")]
  stopifnot(!anyDuplicated(g$key))
  z<-merge(e,g,by="key",suffixes=c(".eqtl",".gwas"))
  z<-z[rsid.eqtl==rsid.gwas & is.finite(beta.gwas)&is.finite(se.gwas)&se.gwas>0]
  stopifnot(nrow(z)>0,!anyDuplicated(z$key))
  fwrite(z,file.path(OUT,paste0(id,"_matched.tsv")),sep="\t")
  gs<-g[position>=min(e$pos37)&position<=max(e$pos37)]
  lead_e<-e$key[which.max(abs(e$beta/e$se))]
  lead_g<-gs$key[which.max(abs(gs$beta/gs$se))]
  qc[[id]]<-data.frame(id=id,n_eqtl=nrow(e),n_gwas_in_region=nrow(gs),shared=nrow(z),
    fraction_eqtl_covered=nrow(z)/nrow(e),lead_eqtl_shared=lead_e %in% z$key,
    lead_gwas_shared=lead_g %in% z$key,
    min_gwas_p=2*pnorm(-max(abs(z$beta.gwas/z$se.gwas))),
    interpretation=if(nrow(z)<1000) "SPARSE_GWAS_EXPLORATORY_ONLY" else "dense_regional_analysis")
  for(window in c(1000000,500000)) for(sdy in c(1,0.8,1.2)) for(prior in c(1e-6,1e-5,1e-4)) {
    zz<-z[abs(pos37-4971625)<=window]
    fit<-withCallingHandlers(coloc.abf(
      list(beta=zz$beta.eqtl,varbeta=zz$se.eqtl^2,type="quant",sdY=sdy,snp=zz$key,position=zz$pos37),
      list(beta=zz$beta.gwas,varbeta=zz$se.gwas^2,type="cc",snp=zz$key,position=zz$pos37),
      p1=1e-4,p2=1e-4,p12=prior),
      warning=function(w){warn<<-c(warn,paste(id,conditionMessage(w)));invokeRestart("muffleWarning")})
    results[[length(results)+1]]<-data.frame(id=id,window_bp=window,sdY=sdy,
      p1=1e-4,p2=1e-4,p12=prior,as.list(fit$summary),check.names=FALSE)
    if(window==1e6&&sdy==1&&prior==1e-5) {
      saveRDS(fit,file.path(OUT,paste0(id,"_default.rds")))
      fwrite(fit$results,file.path(OUT,paste0(id,"_per_variant.tsv")),sep="\t")
    }
  }
}
fwrite(rbindlist(results),file.path(OUT,"PPL_coloc_sensitivity.csv"))
fwrite(rbindlist(qc),file.path(OUT,"coverage_QC.csv"))
writeLines(unique(warn),file.path(OUT,"coloc_warnings.txt"))
# Compare the refreshed original OpenGWAS eQTL release with the complete SMR source.
a<-fread(file.path(ROOT,"regional_data/eqtl-a-ENSG00000118898_GRCh37_region_raw.csv"))
a[,key:=paste(position,pair(ea,nea),sep=":")]
c<-merge(e,a,by="key",suffixes=c(".SMR",".OpenGWAS"))
c[,z_SMR:=beta.SMR/se.SMR]
c[,z_OpenGWAS:=beta.OpenGWAS/se.OpenGWAS]
c[,z_OpenGWAS_aligned:=ifelse(effect_allele==ea,z_OpenGWAS,-z_OpenGWAS)]
fwrite(c,file.path(OUT,"eqtl_source_concordance.tsv"),sep="\t")
fwrite(data.table(n_SMR=nrow(e),n_OpenGWAS=nrow(a),n_shared=nrow(c),
  cor_Z=cor(c$z_SMR,c$z_OpenGWAS_aligned),max_abs_Z_difference=max(abs(c$z_SMR-c$z_OpenGWAS_aligned))),
  file.path(OUT,"eqtl_source_concordance_summary.csv"))
print(rbindlist(results)[window_bp==1e6 & sdY==1 & p12==1e-5])
print(rbindlist(qc))
