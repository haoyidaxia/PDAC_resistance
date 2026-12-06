rm(list = ls())
proj = "GSE293756"

#表达矩阵
exp <- read.csv("GSE293756_STAR_Gene_Counts.csv", row.names = 1)

#临床信息
library(GEOquery)
#读取本地的series_matrix.txt.gz文件
gset <- getGEO(filename = "GSE293756_series_matrix.txt.gz", getGPL = FALSE)
#提取临床信息数据框
clinical <- pData(gset)
exp[1:4,1:4]

#基因过滤
nrow(exp)

#过滤标准2：
#仅保留在一半以上样本里表达的基因
exp = exp[apply(exp, 1, function(x) sum(x > 0) > 0.5*ncol(exp)), ]
nrow(exp)

#分组信息获取
colnames(exp)
library(stringr)

#从列名中提取 "pos" 或 "neg"
Group = str_extract(colnames(exp), "pos|neg")
# 将提取的字符转换为因子，并映射对应的真实分组名称
# "pos" 对应敏感组(Sensitive)，"neg" 对应耐药组(Resistant)
Group = factor(Group, levels = c("pos", "neg"), labels = c("Sensitive", "Resistant"))
# 查看分组结果
table(Group)

#保存数据
save(exp,Group,proj,clinical,file = paste0(proj,".Rdata"))
