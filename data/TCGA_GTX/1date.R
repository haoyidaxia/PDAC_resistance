proj = "Pancreas"
load("Pancreas_tcga_gtex_exp_pd_gr.Rdata")
clinical = pd
clinical[1:4,1:4]

dat = exp
dat = 2^dat - 1
dat[1:4,1:4]

#转换为整数矩阵
exp = round(dat)
#检查
as.character(exp[1:4,1:4])
k = colnames(exp)!="TCGA-25-1870-01";table(k)
exp = exp[,k]

#表达矩阵行名ID转换
library(tinyarray)
exp = trans_exp_new(exp)
exp[1:4,1:4]

#基因过滤
nrow(exp)

#过滤标准1
#仅去除在所有样本里表达量都为零的基因
#exp1 = exp[rowSums(exp)>0,]
#nrow(exp1)
#过滤标准2
#仅保留在一半以上样本里表达的基因
exp = exp[apply(exp, 1, function(x) sum(x > 0) > 0.5*ncol(exp)), ]
nrow(exp)

#分组信息获取
#根据样本ID的第14-15位，给样本分组（tumor和normal）
library(tinyarray)
Group = make_tcga_group(exp)
table(Group)

#保存数据
save(exp,Group,proj,clinical,file = paste0(proj,".Rdata"))
