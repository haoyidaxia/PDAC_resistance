rm(list = ls())
library(tinyarray)
library(WGCNA)
load("GSE183893.Rdata")
#探针表达矩阵转换为基因表达矩阵
#exp = trans_array(exp,ids)
pd = data.frame(Group = Group,PPL = ifelse(exp["PPL",] <= quantile(exp["PPL",],0.25),"Q1",
                                             ifelse(exp["PPL",] <= quantile(exp["PPL",],0.5),"Q2",
                                                    ifelse(exp["PPL",] <= quantile(exp["PPL",],0.75),"Q3","Q4"))))
save(exp,pd,file = "Dat.Rdata")

#表达矩阵数据整理
#首先需要有至少15个样本
#行是样本，列是基因
#不推荐使用全部基因，计算量太大
#也不推荐使用差异分析所得的差异基因，包作者说的
#推荐按照方差或者mad去取前多少个基因，或者保留基因总数的前1/4
rm(list = ls())
load("Dat.Rdata")
boxplot(exp)
exp = log2(exp+1)
exp = limma::normalizeBetweenArrays(exp)

#5000可以改为其他数字，或者保留基因总数的前1/4(round(0.25*nrow(exp)))
#mad为最大值，mad可以改为var（方差）
datExpr = t(exp[order(apply(exp, 1, mad), decreasing = T)[1:5000],])
datExpr[1:4,1:4]

#基因过滤
gsg = goodSamplesGenes(datExpr, verbose = 3)
gsg$allOK #返回TRUE则继续
if (!gsg$allOK){
  #把含有缺失值的基因或样本打印出来
  if (sum(!gsg$goodGenes)>0)
    printFlush(paste("Removing genes:", paste(names(datExpr)[!gsg$goodGenes], collapse = ", ")));
  if (sum(!gsg$goodSamples)>0)
    printFlush(paste("Removing samples:", paste(rownames(datExpr)[!gsg$goodSamples], collapse = ", ")));
  #去掉那些缺失值
  datExpr = datExpr[gsg$goodSamples, gsg$goodGenes]
}

#样本过滤
sampleTree = hclust(dist(datExpr), method = "average")
png(file = "2.sampleClustering.png", width = 2000, height = 2000,res = 300)
par(cex = 0.6)
par(mar = c(0,4,2,0))
plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="", cex.lab = 1.5,
     cex.axis = 1.5, cex.main = 2)
dev.off()
#看有没有自己单独一个分支的样本，
#如果有异常值就需要去掉，根据聚类图自己设置cutHeight参数的值。F改为T;无异常值就不改
if(F){
  clust = cutreeStatic(sampleTree, cutHeight = 170, minSize = 10)
  table(clust) # 0代表切除的，1代表保留的
  keepSamples = (clust!=0)
  datExpr = datExpr0[keepSamples, ]
}else{
  #没有异常样本就不需要去除
  datExpr = datExpr0
}


#表型信息整理
#这个信息来自上面的pd，要求必须是数值型
#这里利用了因子转数字的方法，转换成了数值
library(stringr)
#自己需要的临床信息，每个一列，必须是数值型
table(pd$Group)
table(pd$PPL)
#自己需要的临床信息，每个一列，必须是数值型
traitData = data.frame(
  TvsN = as.numeric(pd$Group == "Resistant"),
  Q1 = as.numeric(pd$PPL == "Q1"),
  Q2 = as.numeric(pd$PPL == "Q2"),
  Q3 = as.numeric(pd$PPL == "Q3"),
  Q4 = as.numeric(pd$PPL == "Q4"))
str(traitData)
table(traitData[,1])
names(traitData)
datTraits = traitData
sampleTree2 = hclust(dist(datExpr), method = "average")
#用颜色表示表型在各个样本的表现: 白色表示低，红色为高，灰色为缺失
traitColors = numbers2colors(datTraits, signed = FALSE)
#把样本聚类和表型绘制在一起
pdf(file = "3.Sample dendrogram and trait heatmap.pdf", width = 10, height = 10)
plotDendroAndColors(sampleTree2, traitColors,
                    groupLabels = names(datTraits),
                    main = "Sample dendrogram and trait heatmap")
dev.off()


#WGCNA正式开始
#软阈值的筛选
#设置一系列软阈值，范围是1-30之间
powers = c(1:10, seq(from = 12, to=30, by=2))
sft = pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)
sft$powerEstimate #推荐的软阈值
#这个结果就是推荐的软阈值，有的数据走到这一步会得到NA，那就要看下面的图选拐点
#cex1一般设置为0.9，不太合适（就是大多数软阈值对应的纵坐标都达不到0.9）时，可以设置为0.8或者0.85
cex1 = 0.9
png(file = "4.Soft threshold.png", width = 2000, height = 1500,res = 300)
par(mfrow = c(1,2))
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",
     ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red")
abline(h=cex1,col="red")
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
dev.off()

#一步构建网络
#如果前面没有得到推荐的软阈值，这里的power就要自己指定一个
#根据上面的图，选择左图纵坐标第一个达到上面设置的cex1值的软阈值
#power = 16
power = sft$powerEstimate
net = blockwiseModules(datExpr, power = power,
                       TOMType = "unsigned", 
                       minModuleSize = 30, 
                       reassignThreshold = 0, 
                       mergeCutHeight = 0.25,
                       deepSplit = 2 ,
                       numericLabels = TRUE,
                       pamRespectsDendro = FALSE,
                       saveTOMs = TRUE,
                       saveTOMFileBase = "WGCNA.tom",
                       verbose = 3)
#deepSplit默认2，调整划分模块的敏感度，值越大，越敏感，得到的模块就越多；
#minModuleSize默认30，参数设置最小模块的基因数，值越小，小的模块就会被保留下来；
#mergeCutHeight默认0.25，设置合并相似性模块的距离，值越小，就越不容易被合并，保留下来的模块就越多。
  
#此处展示得到了多少模块，每个模块里面有多少基因
table(net$colors)
mergedColors = labels2colors(net$colors)
pdf(file = "5.DendroAndColors.pdf", width = 10, height = 6)
plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()
#好的结果就是每个颜色都差不多在一起，（青色和灰色不在考虑范围内）。然后青色和灰色的基因不要太多。
#灰色代表没有合适的聚类，青色是基因数量的模块

#保存每个模块对应的基因
moduleLabels = net$colors
moduleColors = labels2colors(net$colors)
names(moduleColors) = names(moduleLabels)
MEs = net$MEs
geneTree = net$dendrograms[[1]]
gm = data.frame(net$colors)
gm$color = moduleColors
head(gm)
genes = split(rownames(gm),gm$color)
save(genes,file = "genes.Rdata")
#我这里把每个模块对应的基因存为了Rdata，用于数据挖掘下一步需求，提取基因


#模块与表型的相关性
#计算基因与表型的相关性矩阵
nGenes = ncol(datExpr)
nSamples = nrow(datExpr)
MEs0 = moduleEigengenes(datExpr, moduleColors)$eigengenes
MEs = orderMEs(MEs0)
moduleTraitCor = cor(MEs, datTraits, use = "p")
moduleTraitPvalue = corPvalueStudent(moduleTraitCor, nSamples)

#热图
pdf(file = "6.labeledHeatmap.pdf", width = 6, height = 7)
#设置热图上的文字（两行数字：第一行是模块与各种表型的相关系数；第二行是p值）
#signif取有效数字
textMatrix = paste(signif(moduleTraitCor, 2), "\n(",
                   signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) = dim(moduleTraitCor)
par(mar = c(6, 8.5, 3, 3))
#对moduleTraitCor画热图
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(datTraits),
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed (50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.5,
               zlim = c(-1,1),
               main = paste("Module-trait relationships"))

dev.off()


#GS与MM
#GS代表模块里的每个基因与形状的相关性
#MM代表每个基因和所在模块之间的相关性，表示是否与模块的趋势一致
modNames = substring(names(MEs), 3)
geneModuleMembership = as.data.frame(cor(datExpr, MEs, use = "p"))
MMPvalue = as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
names(geneModuleMembership) = paste("MM", modNames, sep="")
names(MMPvalue) = paste("p.MM", modNames, sep="")

#第几列的表型是最关心的，下面的i就设置为几
#与关心的表型相关性最高的模块赋值给下面的module
i = 1
module = "turquoise"

assign(colnames(traitData)[i],traitData[i])
instrait = eval(parse(text = colnames(traitData)[i]))
geneTraitSignificance = as.data.frame(cor(datExpr, instrait, use = "p"))
GSPvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples))
names(geneTraitSignificance) = paste("GS.", names(instrait), sep="")
names(GSPvalue) = paste("p.GS.", names(instrait), sep="")
pdf(file = paste0("7.MM-GS-scatterplot.pdf"), width = 5, height = 5)
column = match(module, modNames) #找到目标模块所在列
moduleGenes = moduleColors==module #找到模块基因所在行
par(mfrow = c(1,1))
verboseScatterplot(abs(geneModuleMembership[moduleGenes, column]),
                   abs(geneTraitSignificance[moduleGenes, 1]),
                   xlab = paste("Module Membership in", module, "module"),
                   ylab = "Gene significance",
                   main = paste("Module membership vs. gene significance\n"),
                   cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = module)
dev.off()

f = data.frame(GS = abs(geneModuleMembership[moduleGenes, column]),
               MM = abs(geneTraitSignificance[moduleGenes, 1]))
rownames(f) = rownames(gm[moduleGenes,])
head(f)


#TOM
#用基因相关性热图的方式展示加权网络，每行每列代表一个基因
#一般取400个基因画就够了
nSelect = 400
set.seed(10)
dissTOM = 1-TOMsimilarityFromExpr(datExpr, power = 6)
select = sample(nGenes, size = nSelect)
selectTOM = dissTOM[select, select]
#再计算基因之间的距离树(对于基因的子集，需要重新聚类)
selectTree = hclust(as.dist(selectTOM), method = "average")
selectColors = moduleColors[select]
library(gplots)
myheatcol = colorpanel(250,'red',"orange",'lemonchiffon')
pdf(file = "8.Sub400-netheatmap.pdf", width = 6, height = 6)
plotDiss = selectTOM^7
diag(plotDiss) = NA #将对角线设成NA，在图形中显示为白色的点，更清晰显示趋势
TOMplot(plotDiss, selectTree, selectColors, col=myheatcol,main = "Network heatmap plot, selected genes")
dev.off()

#模块与表型的相关性
MEs = moduleEigengenes(datExpr, moduleColors)$eigengenes
MET = orderMEs(cbind(MEs, instrait))
pdf(file = "9.Eigengene-dengro-heatmap.pdf", width = 8, height = 6)
par(cex = 0.9)
plotEigengeneNetworks(MET, "", marDendro = c(0,4,1,2), marHeatmap = c(4,4,1,2), cex.lab = 0.8, xLabelsAngle
                      = 90)
dev.off()

pdf(file = "10.Eigengene-dendrogram.pdf", width = 6, height = 6)
par(cex = 1.0)
plotEigengeneNetworks(MET, "Eigengene dendrogram", marDendro = c(0,4,2,0),
                      plotHeatmaps = FALSE)
dev.off()
pdf(file = "11.Eigengene-heatmap.pdf",  width = 6, height = 6)
par(cex = 1.0)
plotEigengeneNetworks(MET, "Eigengene adjacency heatmap", marHeatmap = c(4,5,2,2),
                      plotDendrograms = FALSE, xLabelsAngle = 90)
dev.off()


#相关性分析方法
corType ="pearson"
corFnc = ifelse(corType=="spearman", cor, bicor)
maxPOutliers = ifelse(corType=="pearson",1, 0.05)
#样本聚类
sampleTree = hclust(dist(datExpr), method = "ward.D")
datTraits = traitData
traitColors = numbers2colors(datTraits, signed = FALSE)
pdf("01_sample_clustering.pdf", width = 6, height = 6)
plotDendroAndColors(sampleTree, traitColors,
                    groupLabels = names(datTraits),
                    main = "Sample dendrogram and trait heatmap")
dev.off()


#软阈值选择
#power <- 16
powers = c(c(1:10), seq(from = 12, to=30, by=2))
sft = pickSoftThreshold(datExpr, powerVector=powers, networkType="unsigned", verbose=5)

#绘制软阈值图
pdf('02_soft_threshold.pdf', width = 8, height = 6) # 稍微加宽一点，防止左右两图太挤
par(mfrow = c(1,2))
cex1 = 0.9
#左图：Scale Free Topology Model Fit
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)", ylab="Scale Free Topology Model Fit, signed R^2",
     type="n", main = "Scale independence")

#画点
points(sft$fitIndices[,1], -sign(sft$fitIndices[,3]) * sft$fitIndices[,2],
       pch = 21,        #圆形符号
       bg = "#31508B",  #填充蓝色
       col = "#31508B", #边框蓝色
       cex = 2)         #圆圈大小

#写标签
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers, cex=cex1, col="white")

abline(h=0.85, col="black", lty=2) #添加虚线参考线

#右图：Mean Connectivity
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)", ylab="Mean Connectivity", 
     type="n", main = "Mean connectivity")
#画点
points(sft$fitIndices[,1], sft$fitIndices[,5],
       pch = 21,        #圆形符号
       bg = "#31508B",  #填充蓝色
       col = "#31508B", #边框蓝色
       cex = 2)         #圆圈大小
#写标签
text(sft$fitIndices[,1], sft$fitIndices[,5], 
     labels=powers, cex=cex1, col="white")
dev.off()


#使用blockwiseModules构建网络
#定义变量
power <- 16
nGenes <- ncol(datExpr)
#提取结果
moduleLabels = net$colors
moduleColors = labels2colors(moduleLabels)
MEs = net$MEs
geneTree = net$dendrograms[[1]]
colnames(MEs) = paste0("ME", labels2colors(as.numeric(str_replace_all(colnames(MEs), "ME", ""))))
MEs_col = orderMEs(MEs)
final_moduleColors = moduleColors
#将表达矩阵转换为一个颜色矩阵，使用log10（FPKM+1）
expColor=t(numbers2colors(log10(datExpr+1),colors=blueWhiteRed(100),naColor="grey"))
colnames(expColor)=rownames(datExpr)

names(final_moduleColors) = names(net$colors)
pdf("03_module_dendrogram.pdf", width = 10, height = 6)
plotDendroAndColors(geneTree, final_moduleColors, "Module colors",
                    groupLabels = ,
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Gene clustering dendrogram")

#图形可视化：基因的层次聚类树状图+基因模块+各样品表达情况
#初始化一个空列表，用于存储每个性状的计算结果
GS_list <- list()
#获取表型数据的列名（用于给结果命名）
trait_names <- colnames(traitData)
#循环遍历每个性状
for (i in 1:ncol(traitData)) {
  #获取当前列的表型数据向量
  current_trait <- traitData[, i]
  #计算相关性（Gene Significance）
  #use = "pairwise.complete.obs"  #处理缺失值
  #method = "pearson" 或 "spearman"  #根据需求选择
  current_cor <- cor(datExpr, current_trait, use = "pairwise.complete.obs")
  
  #将结果存入列表
  GS_list[[i]] <- current_cor
}
#将列表合并成矩阵/数据框
#do.call(cbind, ...)会将列表中的向量按列合并
GS_matrix <- as.data.frame(do.call(cbind, GS_list))
#设置列名（对应表型名称）
colnames(GS_matrix) <- trait_names
GS_matrix <- t(GS_matrix)
#查看结果
head(GS_matrix)
head(datExpr)

expColor=t(numbers2colors(GS_matrix,colors=blueWhiteRed(100),naColor="grey"))
colnames(expColor)=rownames(GS_matrix)

plotDendroAndColors(net$dendrograms[[1]],
                    colors=cbind(moduleColors[net$blockGenes[[1]]],expColor),
                    c("Module",colnames(expColor)),
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)


dev.off()

column = match(module, modNames) #找到目标模块所在列
moduleGenes = moduleColors==module #找到模块基因所在行
pdf("04_correlation.pdf", width = 6, height = 6)
par(mfrow = c(1,1))

#绘制散点图
verboseScatterplot(abs(geneModuleMembership[moduleGenes, column]),
                   abs(geneTraitSignificance[moduleGenes, 1]),
                   xlab = paste("Module Membership in", module, "module"),
                   ylab = "Gene significance",
                   main = paste("Module membership vs. gene significance\n"),
                   cex.main = 1.2, 
                   cex.lab = 1.2, 
                   cex.axis = 1.2, 
                   col = "#2E478C",
                   pch = 20, #实心点
                   cex = 1  #点的大小
)
#计算线性模型 (lm) 用于回归线
#注意：这里必须再次提取数据，或者保存之前的变量
x_data <- abs(geneModuleMembership[moduleGenes, column])
y_data <- abs(geneTraitSignificance[moduleGenes, 1])

#拟合线性模型
model <- lm(y_data ~ x_data)

#添加回归线 (实线)
#lwd 是线宽，col 是颜色
abline(model, col = "black", lwd = 2)

#添加置信区间或平滑线(Loess)
#如果数据非线性，Loess 线通常比线性回归线更贴合
#lines(lowess(x_data, y_data), col = "blue", lwd = 2, lty = 2)

#在图上显示相关系数R和P值
#计算皮尔逊相关系数
cor_val <- cor(x_data, y_data, use = "pairwise.complete.obs")
#计算P值
p_val <- cor.test(x_data, y_data)$p.value

#将数值格式化为字符串
text_str <- paste0("r = ", round(cor_val, 2), "\nP = ", format.pval(p_val, digits = 2))
dev.off()

#安装并加载必要的包
library(ggplot2)
library(dplyr)

#假设 moduleColors 是你 WGCNA 跑出来的颜色向量
#比如: moduleColors <- net$colors

#统计每个模块的基因数量并计算百分比
color_counts <- table(moduleColors)
color_counts = color_counts[c("turquoise","grey","blue","brown")]
color_pct <- round(prop.table(color_counts) * 100, 1)

#转换为数据框
df_real <- data.frame(
  Module = names(color_pct),
  Percentage = as.numeric(color_pct)
)

#按照百分比大小排序
df_real <- df_real[order(-df_real$Percentage), ]

#自动生成标签
df_real$Label <- paste0(df_real$Module, "\n", df_real$Percentage, "%")

#用原生的颜色向量直接画图
pie(df_real$Percentage, 
    labels = df_real$Label, 
    col = df_real$Module, #WGCNA的颜色名可以直接作为 R 的颜色参数
    border = "white",
    main = "Module color distribution")


if(!require("multtest"))source("http://bioconductor.org/biocLite.R")
#remotes::install_github("zdk123/SpiecEasi")
if(!require("win.binary"))remotes::install_local("SpiecEasi-master.zip")
if(!require("ggNetView"))remotes::install_local("ggNetView-main.zip")

#提取你想要画的基因 (强烈建议只画核心 Hub 基因)
#假设我们要画 blue 和 turquoise 模块，每个模块挑前 100 个连通性最强的基因
target_modules <- unique(moduleColors)
plot_genes <- c()

#计算MM值以挑选核心基因
geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
names(geneModuleMembership) <- paste("MM", substring(names(MEs), 3), sep="")

for (mod in target_modules) {
  mod_genes <- names(moduleLabels)[moduleColors == mod]
  #根据该模块的MM值降序排列，取前100个
  mod_mm <- abs(geneModuleMembership[mod_genes, paste0("MM", mod)])
  sorted_genes <- mod_genes[order(mod_mm, decreasing = TRUE)]
  plot_genes <- c(plot_genes, sorted_genes[1:min(length(sorted_genes), 30)])
}


#加载并清洗 TOM 矩阵
# 加载你跑 blockwiseModules 时保存的 TOM 文件
# (如果你是分步法，TOM_matrix 可能已经在你的环境变量里了)
load(file = "WGCNA.tom-block.1.RData") 
TOM_matrix <- as.matrix(TOM)

#给矩阵赋予正确的基因名(行列名)
rownames(TOM_matrix) <- colnames(datExpr)
colnames(TOM_matrix) <- colnames(datExpr)

#从巨大的矩阵中，切出刚刚挑选的核心基因子矩阵
sub_TOM <- TOM_matrix[plot_genes, plot_genes]

#清除基因与自身的连线 (对角线设为 0)
diag(sub_TOM) <- 0

#准备节点注释表 (给节点上色用)
# 必须要有行名，且必须要有用于分组的列（如 Modularity）
names(moduleColors) = names(moduleLabels) 
node_anno <- data.frame(
  node_name = plot_genes,
  Modularity = moduleColors[plot_genes] #获取这些基因对应的模块颜色
)
rownames(node_anno) <- plot_genes


#使用 ggNetView 构建最终的 obj 
#已经完成了 WGCNA 并拥有以下变量：
#net$colors (模块颜色)
#TOM (计算好的拓扑重叠矩阵)

module_df <- data.frame(
  ID = plot_genes,   #对应基因名
  Module = moduleColors[plot_genes]      #必须叫Module
)

wgcna_tom_edgedf <- trans_TOM_in_WGCNA(
  TOM = as.matrix(sub_TOM), 
  mat = datExpr[,plot_genes], 
  threshold = 0.1, 
  top_k = 20
)

#再次构建对象
g_obj <- build_graph_from_wgcna(
  wgcna_tom = wgcna_tom_edgedf,
  module = module_df,             
  directed = FALSE,
  seed = 1115
)
#绘图
p_wgcna <- ggNetView(
  g_obj,
  layout = "gephi",
  pointsize = c(4),
  node_add = 2,
  r = 1,
  center = FALSE,
  shrink = 0.75,
  add_outer = F,
  label = T
) #+
#scale_color_identity() #因为你的 Module 列存的是颜色名，直接映射即可

pdf("12.ggNetView_Network.pdf", width = 13, height = 8)
p_wgcna
dev.off()