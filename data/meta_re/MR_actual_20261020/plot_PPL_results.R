# Figure contract: regional evidence and prior sensitivity assess whether
# a shared causal variant is supported; posterior probabilities are not CIs.
# Quantitative grid; R only; 183 mm width; editable PDF/SVG and 600-dpi TIFF.
# All variants in the supplied region are plotted, including unmatched variants.
ROOT <- "D:/study/bioinformatics/resource/PDAC_resis/data/meta_re/MR_actual_20261020"
.libPaths(c("C:/Users/19104/AppData/Local/R/win-library/4.5",.libPaths()))
library(data.table)
library(ggplot2)
library(patchwork)
FIG <- file.path(ROOT,"figures")
dir.create(FIG,showWarnings=FALSE)
theme_set(theme_classic(base_size=8,base_family="Arial")+
  theme(axis.line=element_line(linewidth=0.3),axis.ticks=element_line(linewidth=0.3),
        strip.text=element_text(size=8),plot.title=element_text(size=9,face="bold"),
        legend.text=element_text(size=8),legend.title=element_text(size=8),
        plot.tag=element_text(size=10,face="bold")))
save_fig <- function(p,name,height=150) {
  base <- file.path(FIG,name)
  svglite::svglite(paste0(base,".svg"),width=183/25.4,height=height/25.4)
  print(p);dev.off()
  cairo_pdf(paste0(base,".pdf"),width=183/25.4,height=height/25.4,family="Arial")
  print(p);dev.off()
  ragg::agg_tiff(paste0(base,".tiff"),width=183,height=height,units="mm",res=600)
  print(p);dev.off()
  ragg::agg_png(paste0(base,".png"),width=183,height=height,units="mm",res=300)
  print(p);dev.off()
}
e <- fread(file.path(ROOT,"regional_data/PPL_eqtlgen_GRCh37_GRCh38.csv"))
e[,key:=paste(pos38,paste(pmin(effect_allele,other_allele),pmax(effect_allele,other_allele),sep="/"),sep=":")]
neglogp <- function(beta,se) -log(2)/log(10)-pnorm(-abs(beta/se),log.p=TRUE)/log(10)
for(id in c("GCST90018673","GCST90018893")) {
  z <- fread(file.path(ROOT,"public_results",paste0(id,"_coloc_matched_all.tsv")))
  g <- fread(file.path(ROOT,"regional_data",paste0(id,"_GRCh38_16_3800000_6100000.tsv")))
  g<-g[base_pair_location>=min(e$pos38)&base_pair_location<=max(e$pos38)]
  g[,key:=paste(base_pair_location,paste(pmin(effect_allele,other_allele),pmax(effect_allele,other_allele),sep="/"),sep=":")]
  d <- rbind(
    data.table(position=e$pos38,value=neglogp(e$beta,e$se),panel="eQTLGen PPL expression",shared=e$key %in% z$key),
    data.table(position=g$base_pair_location,value=neglogp(g$beta,g$standard_error),panel=paste(id,"pancreatic cancer"),shared=g$key %in% z$key))
  d[,coverage:=ifelse(shared,"Shared variants","Not shared")]
  d[,panel:=factor(panel,levels=c("eQTLGen PPL expression",paste(id,"pancreatic cancer")))]
  fwrite(d,file.path(FIG,paste0(id,"_regional_source.csv")))
  p<-ggplot(d,aes(position/1e6,value,color=coverage))+
    geom_point(size=0.55,alpha=0.65)+
    facet_wrap(~panel,ncol=1,scales="free_y")+
    scale_color_manual(values=c("Not shared"="#b8b8b8","Shared variants"="#2166ac"))+
    labs(x="Chromosome 16 position (GRCh38, Mb)",y="-log10(P)",color=NULL)+
    theme(legend.position="bottom")
  save_fig(p,paste0(id,"_regional_associations"),135)
}
for(id in c("bbj-a-140","ieu-a-822")) {
  z<-fread(file.path(ROOT,"api_coloc_results",paste0(id,"_matched.tsv")))
  g<-fread(file.path(ROOT,"regional_data",paste0(id,"_GRCh37_region_raw.csv")))
  g<-g[position>=min(e$pos37)&position<=max(e$pos37)]
  key37<-function(pos,a,b) paste(pos,paste(pmin(a,b),pmax(a,b),sep="/"),sep=":")
  d<-rbind(
    data.table(position=e$pos37,value=neglogp(e$beta,e$se),panel="eQTLGen PPL expression",
               shared=key37(e$pos37,e$effect_allele,e$other_allele) %in% z$key),
    data.table(position=g$position,value=neglogp(g$beta,g$se),panel=paste(id,"pancreatic cancer"),
               shared=key37(g$position,g$ea,g$nea) %in% z$key))
  d[,coverage:=ifelse(shared,"Shared variants","Not shared")]
  d[,panel:=factor(panel,levels=c("eQTLGen PPL expression",paste(id,"pancreatic cancer")))]
  fwrite(d,file.path(FIG,paste0(id,"_regional_source.csv")))
  p<-ggplot(d,aes(position/1e6,value,color=coverage))+
    geom_point(size=0.55,alpha=0.65)+facet_wrap(~panel,ncol=1,scales="free_y")+
    scale_color_manual(values=c("Not shared"="#b8b8b8","Shared variants"="#2166ac"))+
    labs(x="Chromosome 16 position (GRCh37, Mb)",y="-log10(P)",color=NULL,
         title=if(id=="ieu-a-822") "Sparse PanScan coverage: exploratory only" else NULL)+
    theme(legend.position="bottom")
  save_fig(p,paste0(id,"_regional_associations"),135)
}
s<-fread(file.path(ROOT,"public_results/PPL_coloc_prior_window_scale_sensitivity.csv"))
if(file.exists(file.path(ROOT,"api_coloc_results/PPL_coloc_sensitivity.csv")))
  s<-rbindlist(list(s,fread(file.path(ROOT,"api_coloc_results/PPL_coloc_sensitivity.csv"))),fill=TRUE)
s<-s[sdY==1]
s[,window:=factor(window_bp,levels=c(1000000,500000),labels=c("+/- 1 Mb","+/- 0.5 Mb"))]
s[id=="ieu-a-822",id:="ieu-a-822 (sparse; exploratory)"]
fwrite(s,file.path(FIG,"prior_sensitivity_source.csv"))
p<-ggplot(s,aes(p12,PP.H4.abf,color=window,shape=window,group=window))+
  geom_line(linewidth=0.45)+geom_point(size=1.8)+
  geom_hline(yintercept=0.8,linetype=2,color="#777777",linewidth=0.3)+
  scale_x_log10(breaks=c(1e-6,1e-5,1e-4),labels=c("1e-6","1e-5","1e-4"))+
  scale_y_continuous(limits=c(0,1),breaks=seq(0,1,0.2))+
  scale_color_manual(values=c("#2166ac","#b35806"))+
  facet_wrap(~id,ncol=2)+
  labs(x="Prior probability of a shared association (p12)",y="Posterior probability PP.H4",
       color="Region",shape="Region")+
  theme(legend.position="bottom")
save_fig(p,"PPL_coloc_prior_sensitivity",135)
writeLines(c(
"Regional plots: each point is a variant; two-sided normal-approximation P values from beta/SE.",
"All regional variants are shown. Gray denotes variants not used in the strict shared set.",
"Shared sets require matching coordinates, allele pairs and rsID; source data include every plotted row.",
"Y axes differ between expression and disease association panels. These are not biological replicates.",
"Prior plots: p1=p2=1e-4, sdY=1; all three p12 values and both region windows shown.",
"The dashed PP.H4=0.8 line is a descriptive reference, not a hypothesis-test threshold or CI.",
"No error bars apply to deterministic posterior calculations; uncertainty across priors is shown explicitly.",
"No stochastic subsampling or image manipulation was used.",
"PDF and SVG preserve text; PNG preview and TIFF created exclusively in R."
),file.path(FIG,"figure_legend_and_QA.txt"))
