#irGSEA同时运6种主流打分算法，通过取平均值的方式降低假阳性
#加载前期注释好的Seurat对象以及目标基因panel
rm(list = ls())
#基础设置
options(download.file.method = 'libcurl')
options(url.method='libcurl')
options(BIOCONDUCTOR_ONLINE_VERSION_DIAGNOSIS=TRUE)

#加载分析包
library(Seurat)
library(irGSEA)
library(rio)
library(ggplot2)
library(paletteer)
library(ggpubr)
library(tidyr)
library(dplyr)
library(scop)

#创建结果输出目录
dir.create("score", showWarnings = FALSE)

#加载单细胞对象
scRNA <- readRDS("sce_celltype.rds")
table(Idents(scRNA))

#读取目标基因集
rrgene = rio::import("../meta/meta_gene.txt", header = FALSE)[,1]
head(rrgene)

rrgene <- unique(rrgene)
rrgene <- rrgene[!is.na(rrgene) & rrgene != ""]

#构建 Geneset：务必与表达矩阵基因名对齐取交集
rrgene <- intersect(rrgene,rownames(scRNA));length(rrgene)

rr_list <- list(RR_panel = rrgene)

#irGSEA多算法并行打分
#为了防止某个算法因数据稀疏性报错而导致整个流程中断，
#采用tryCatch机制进行错误捕获，并加入了断点续传设计。

#定义需要运行的打分算法
methods <- c(
  "AUCell",
  "UCell",
  "singscore",
  "AddModuleScore"
)

#循环计算
res_list <- vector("list", length(methods))
names(res_list) <- methods

rf = "score/score.Rdata"
if(!file.exists(rf)){
  for (m in methods) {
    message("Running irGSEA: ", m)
    
    res_list[[m]] <- tryCatch(
      irGSEA.score(
        object  = scRNA,
        assay   = "RNA",
        slot    = "data",   # 该参数在输入Seurat对象时生效。AddModuleScore和VAM应使用data数据，而VISION、gficf和pagoda2应使用counts数据
        custom  = TRUE,     #默认值为 False。当输入自定义基因集时，将其设置为 True
        geneset = rr_list,  # 默认值为NULL。以列表形式输入自定义基因集，列表中的每个元素代表一个基因集
        msigdb  = FALSE,    #默认值为True。你可以从msigdb数据库获取集合基因集。当custom设置为true时，此选项将被忽略
        method  = m,        #这里一次跑一种方法，一共跑六种
        seeds   = 123,
        ncores  = 1,
        minGSSize = 1,
        maxGSSize = 2000
      ),
      error = function(e) {
        message("FAILED: ", m, " | ", conditionMessage(e))
        NULL
      }
    )
    
    #可选：每次跑完就落盘，防止中途断掉全丢
    # saveRDS(res_list[[m]], file = paste0("irGSEA_", m, ".rds"))
  }
  rr_all = lapply(1:length(res_list), function(i){
    message("Processing: ", names(res_list)[i])
    #提取第2个assay中的数据
    dat <- res_list[[i]]@assays[[2]]$data
    #转置：由 1 x N 变为 N x 1
    dat_t <- t(dat) 
    #将列名命名为对应的算法名称
    colnames(dat_t) <- names(res_list)[i]
    return(as.matrix(dat_t)) #转为普通矩阵方便后续计算
  })
  
  #现在合并结果将是 N个细胞 x 6种方法
  rr_all = do.call(cbind, rr_all)
  save(rr_all, file = rf)
}else{
  load(rf)
}
fai = setdiff(methods,colnames(rr_all));fai

identical(rownames(rr_all),colnames(scRNA))

apply(rr_all, 2, range)

#评分标准化与Seurat原生可视化
#不同算法的得分量纲完全不同（如有的含负数，有的很大），无法直接取平均
#需要先对每种算法的得分进行Min-Max归一化(0到1之间)，然后再计算综合平均分(Scoring)
#Min-Max归一化
rr_normalized <- apply(rr_all, 2, function(x) {
  (x - min(x)) / (max(x) - min(x))
})

#计算细胞综合得分（6种方法的平均分）
Scoring <- rowMeans(rr_normalized)

#整合到 Seurat 对象的 meta.data 中
scRNA@meta.data<-cbind(scRNA@meta.data,rr_normalized, Scoring)
#剔除可能重复的列名
scRNA@meta.data<-scRNA@meta.data[,!duplicated(colnames(scRNA@meta.data))]

colnames(scRNA@meta.data)
saveRDS(scRNA, "scRNA_finally0.rds")

#气泡图展示不同算法得分在各细胞亚群中的表达特征
all_scores <- c(colnames(rr_all), "Scoring")
p1 <- DotPlot(scRNA, features = all_scores, scale = FALSE) +
  RotatedAxis() +
  scale_color_gradientn(colours=paletteer::paletteer_c("grDevices::Zissou 1", 30))

print(p1)

#综合得分 (Scoring)
#小提琴图展示综合得分 (Scoring) 在各亚群的分布
mean_score <- mean(scRNA@meta.data$Scoring, na.rm = TRUE)

p2 <- ggplot(scRNA@meta.data, 
             aes(x = celltype, y = Scoring, fill = celltype)) +
  geom_violin(trim = FALSE) +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  scale_fill_paletteer_d("ggsci::default_jco") +
  geom_hline(yintercept = mean_score, linetype = 2, color = "darkred") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank(),
        legend.position = "none") +
  labs(titley = "Average RR Score")

print(p2)

#组间差异检验(疾病 vs 对照)
#提取临床分组信息 (根据 orig.ident 提取去除数字后的分组名)
scRNA$group <- ifelse(startsWith(scRNA$orig.ident, "T"), "Tumor", "Normal")
table(scRNA$group)

#分组双侧小提琴图 + Wilcoxon秩和检验
p3 <- ggplot(scRNA@meta.data, aes(x = celltype,
                                  y = Scoring,
                                  fill = group)) +
  geom_violin(trim = FALSE, 
              position = position_dodge(width = 0.8),
              alpha = 1,
              width = 0.9) +
  geom_boxplot(
    width = 0.1,           #箱线图宽度（相对于小提琴）
    color = "black",       #边框颜色
    outlier.shape = NA,    #不显示异常点
    size = 0.5,            #边框粗细
    position = position_dodge(width = 0.8)  #对齐位置
  ) +
  scale_fill_paletteer_d("ggsci::default_jco") +
  #geom_hline(yintercept = 0.5,linetype = 2,color = "darkred")+
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title.x = element_blank(),
    legend.position = "top",
  ) +
  labs(title = "",y = "Average RR Score", fill = "Group")+
  #统计检验 - 在每个seurat_annotations内部比较两个group
  stat_compare_means(
    aes(group = group),  # 比较group
    method = "wilcox.test",
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c("***", "**", "*", "ns")
    ),
    label = "p.signif",
    label.y = max(scRNA@meta.data$Scoring, na.rm = TRUE) * 1.1,  # 调整标记位置
    vjust = 0.5
  )
print(p3)

#及时保存带有丰富打分信息的metadata
phe <- scRNA@meta.data
save(phe, file = "score/score_phe.Rdata")

#气泡图
#数据塑形(长数据转换)
score_cols <- colnames(rr_all)
plot_data <- scRNA@meta.data %>%
  mutate(cell_type = Idents(scRNA)) %>% 
  select(all_of(c("cell_type", score_cols))) %>% 
  pivot_longer(cols = all_of(score_cols), names_to = "Method", values_to = "Score")

#计算每个细胞亚群中，不同算法的平均得分与阳性细胞比例
plot_summary <- plot_data %>%
  group_by(cell_type, Method) %>%
  summarise(
    avg_score = mean(Score),
    pct_expressed = sum(abs(Score) > 0) / n() * 100,
    .groups = "drop"
  )

#按列(Method)对均值进行再标准化，拉开视觉色差
plot_summary <- plot_summary %>%
  group_by(Method) %>%
  mutate(avg_score_scaled = (avg_score - min(avg_score)) / (max(avg_score) - min(avg_score))) %>%
  ungroup()

#绘制自定义气泡图
p4 <- ggplot(plot_summary, aes(x = Method, y = cell_type)) +
  geom_point(aes(size = pct_expressed, color = avg_score_scaled)) +  
  scale_size_continuous(range = c(0, 6), name = "Percent") +
  scale_color_paletteer_c("grDevices::Zissou 1", name = "Nom_Score") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = element_blank())

print(p4)
