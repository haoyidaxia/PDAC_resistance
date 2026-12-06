#整理表达矩阵
#表达矩阵只需要tumor数据，不要normal，将其去掉，新表达矩阵数据命名为exprSet
#临床信息需要进一步整理，成为生存分析需要的格式，新临床信息数据命名为meta
rm(list=ls())
proj = "TCGA-PAAD"
load(paste0(proj,".Rdata"))
library(stringr)

#去除normal样本
table(Group)
exprSet = exp[,Group=='tumor']
ncol(exp)
ncol(exprSet)

#基因过滤（因为样本总数改变，所以应再次过滤）
#标准1：至少要在50%的样本里表达量大于0（最低标准）
#exp(600样本)满足‘至少在300个样本里表达量>0’，不能等同于exprSet(500样本)满足‘至少在250个样本里表达量>0’
#k = apply(exprSet,1, function(x){sum(x>0)>0.5*ncol(exprSet)});table(k)
#exprSet = exprSet[k,]
#nrow(exprSet)

#标准2：至少在一半以上样本里表达量＞10
k = apply(exprSet,1, function(x){sum(x>10)>0.5*ncol(exprSet)});table(k)
exprSet = exprSet[k,]
nrow(exprSet)

#使用logCPM或logTPM数据
#基因过滤应在数据标准化之前
#cpm
#exprSet = log2(edgeR::cpm(exprSet)+1)
#tmp
exprSet[1:4,1:4]
load("paad_tpm.Rdata") #微云里的tpm数据
paad_tpm[1:4,1:4]
library(tinyarray)
paad_tpm = trans_exp_new(paad_tpm)
paad_tpm = log2(paad_tpm+1)
paad_tpm = paad_tpm[rownames(exprSet),colnames(exprSet)]
exprSet= paad_tpm
exprSet[1:4,1:4]
boxplot(exprSet[,1:10])

#样本与病人（有的病人会有两个或两个以上的肿瘤样本，就有重复）
#1.以病人为中心，对表达矩阵的列按照病人ID去重复，每个病人只保留一个样本
exprSet = exprSet[,sort(colnames(exprSet))]
k = !duplicated(str_sub(colnames(exprSet),1,12));table(k)
exprSet = exprSet[,k] 
ncol(exprSet)
#2.以样本为中心，如果每个病人有多个样本则全部保留(删掉这一段代码)

#数据合并
#xena单独整理了生存信息，把它和临床信息合并到一起
library(dplyr)
surv = read.delim("TCGA-PAAD.survival.tsv") #百度网盘
meta = left_join(surv,clinical,by = c("X_PATIENT"= "bcr_patient_barcode"))
nrow(meta)
length(unique(meta$sample))
meta = distinct(meta,sample,.keep_all = T) #按样本去重复

#样本过滤（个别列名需修改）
#去掉生存信息不全或者生存时间小于30天的样本
k1 = meta$OS.time >= 30;table(k1)
k2 = !(is.na(meta$OS.time)|is.na(meta$OS));table(k2)
meta = meta[k1&k2,]

#选列
tmp = data.frame(colnames(meta))
#View(tmp)

#选择需要的列，简化列名
meta = meta[,c(
  'sample',
  'OS',
  'OS.time',
  'age_at_initial_pathologic_diagnosis',
  'gender' ,
  'stage_event_pathologic_stage',
  'stage_event_tnm_categories'
)]
colnames(meta)=c('ID','event','time','age','gender','stage','TNM')
str(meta)
#将因子列转换为字符列
meta$gender = as.character(meta$gender)
meta$stage = as.character(meta$stage)
meta$TNM = as.character(meta$TNM)

#结局事件转换
#生存分析的输入数据里，要求结局事件必须用0和1表示，1表示阳性结局
#xena的数据是整理好的，其他来源的需要自行检查和整理
table(meta$event)
#自行整理的例子：
#a = c("Dead", "Dead", "Alive", "Dead", "Alive")
#ifelse(a=="Alive",0,1)

#生存时间转换：认清生存时间的单位（通常是月，也可以用天和年）
range(meta$time)
meta$time = meta$time/30
range(meta$time)

#数据整理
meta[meta==""] = NA #缺失的信息用NA代替
table(meta$stage) #stage分类过多（去除A,B,C，只保留1，2，3）
meta$stage = meta$stage %>% 
  str_remove_all("Stage |A|B|C") 
table(meta$stage,useNA = "always") #显示NA个数
table(meta$gender,useNA = "always")

#TNM拆分（特殊情况：没有N的，手动加上NX）
table(meta$TNM %>% str_detect("N"))
n = which(! meta$TNM %>% str_detect("N"))
meta$TNM[n]
meta$TNM[n] ="T1NXMX"
tnm = meta$TNM %>% 
  str_remove_all("a|b|c") %>%
  str_split("T|N|M",simplify = T) %>% 
  as.data.frame() %>% select(-1) 
head(tnm)
colnames(tnm) = c("T","N","M")
table(tnm$M,useNA = "always")
tnm = apply(tnm,2,as.numeric) #转换数值型，X无法转换，正好变成NA
meta = cbind(meta[,-7],tnm)

#检查
str(meta)

#实现表达矩阵与临床信息的匹配：meta的每一行与exprSet每一列一一对应
rownames(meta) <- meta$ID
head(rownames(meta))
head(colnames(exprSet))
colnames(exprSet) = str_sub(colnames(exprSet),1,16)
s = intersect(rownames(meta),colnames(exprSet));length(s)
exprSet = exprSet[,s]
meta = meta[s,]
dim(exprSet)
dim(meta)
identical(rownames(meta),colnames(exprSet))
meta = meta[,-1]
save(meta,exprSet,file = paste0(proj,"_sur_model.Rdata"))
