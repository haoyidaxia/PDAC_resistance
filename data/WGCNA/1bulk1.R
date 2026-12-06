rm(list = ls())
proj = "GSE183893"

#测试单个文件读取
f_test = "GSM5573306_1L.genes.results.gz"
a <- read.table(paste0("GSE183893_RAW/", f_test),
                header = TRUE,       
                sep = "\t",          
                check.names = FALSE, 
                stringsAsFactors = FALSE)

a_subset <- a[, c(1, 6)]

#去重：保留第一次出现的gene_id
a_subset <- a_subset[!duplicated(a_subset[, 1]), , drop = FALSE]

#设置行名并移除第一列
rownames(a_subset) <- a_subset[, 1]
a_final <- a_subset[, -1, drop = FALSE]

#查看结果
head(a_final)

#列出目录下的所有文件
bs = dir("GSE183893_RAW/")

#批量读取
dat = lapply(bs, function(f){
  #读取文件
  temp <- read.table(paste0("GSE183893_RAW/", f),
                     header = TRUE,
                     sep = "\t",
                     check.names = FALSE,
                     stringsAsFactors = FALSE)
  
  #只保留第1列和第6列
  temp <- temp[, c(1, 6)]
  
  #按第一列去重，只保留第一次出现的行
  temp <- temp[!duplicated(temp[, 1]), , drop = FALSE]
  
  #将第一列设为行名，并移除该列
  rownames(temp) <- temp[, 1]
  temp <- temp[, -1, drop = FALSE]
  
  #修改列名为文件名
  #使用sub函数进行正则替换，去掉末尾
  new_col_name <- sub("\\.genes\\.results\\.gz$", "", f)
  colnames(temp) <- new_col_name
  
  #返回处理好的数据框
  return(temp)
})

#合并所有样本的数据
exp = do.call(cbind, dat)
#查看结果前几行和前几列
head(exp)[, 1:5]
# 检查合并后的矩阵维度
dim(exp)
head(exp)

#临床信息
library(GEOquery)
#读取本地的series_matrix.txt.gz文件
gset <- getGEO(filename = "GSE183893_series_matrix.txt.gz", getGPL = FALSE)
#提取临床信息数据框
clinical <- pData(gset)

#表达矩阵行名ID转换
library(tinyarray)
exp = trans_exp_new(exp)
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

#获取列名
sample_names <- colnames(exp)

#提取GSM编号中的数字部分
#正则表达式"GSM(\\d+)"会匹配GSM后面的数字，str_match返回矩阵，取第二列即为数字
gsm_numbers <- str_match(sample_names, "GSM(\\d+)")[, 2]

#提取最后两位数字
#使用substr或str_sub提取字符串的最后两个字符
last_two_digits <- str_sub(gsm_numbers, -2, -1)

#转换为数值型以便比较
last_two_num <- as.integer(last_two_digits)

#根据规则分组
Group <- ifelse(last_two_num >= 6 & last_two_num <= 14, "Sensitive", 
                ifelse(last_two_num >= 15 & last_two_num <= 22, "Resistant", NA))

#转换为因子
Group <- factor(Group, levels = c("Sensitive", "Resistant"))

#查看分组统计
table(Group)

#检查是否有NA值
if(any(is.na(Group))){
  warning("存在未分组的样本，请检查列名：")
  print(sample_names[is.na(Group)])
}

#保存数据
save(exp,Group,proj,clinical,file = paste0(proj,".Rdata"))
