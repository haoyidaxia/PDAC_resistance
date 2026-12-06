#查看TCGA的33个project
rm(list = ls())
library(TCGAbiolinks)
library(stringr)
library(SummarizedExperiment)
projs <- getGDCprojects()$project_id %>% 
  str_subset("TCGA")
projs
#下载对应癌症的count及临床信息数据

#加载表达矩阵
proj = "TCGA-PAAD"
load("paad_exp.Rdata")
exp = paad

#加载临床信息
load("paad_clinical.Rdata")
clinical = paad_clinical

#表达矩阵行名ID转换
library(tinyarray)
exp = trans_exp_new(exp)
exp[1:4,1:4]

#基因过滤
#过滤之前的基因数量
nrow(exp)
#过滤标准1：仅去除在所有样本里表达量都为零的基因
#exp1 = exp[rowSums(exp)>0,]
#nrow(exp1)
#过滤标准2：仅保留在一半以上样本里表达的基因
exp = exp[apply(exp, 1, function(x) sum(x > 0) > 0.5*ncol(exp)), ]
nrow(exp)

#获取分组信息
#根据样本ID的第14-15位，给样本分组（tumor和normal）
Group = make_tcga_group(exp)
table(Group)

#保存数据
save(exp,Group,proj,clinical,file = paste0(proj,".Rdata"))