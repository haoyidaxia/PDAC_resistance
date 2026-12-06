rm(list=ls())
library(Seurat)
library(stringr)
#devtools::install_github("ShellyCoder/cellcall")
library(cellcall)
library(ggplot2)
library(ComplexHeatmap)
library(grid)

#加载全局数据
scRNA <- readRDS("scRNA_finally.rds")

#检查最终分组 (确保 RRhigh 和 RRlow 成功分离)
table(scRNA$fine_celltype)

#构建CellCall对象与通讯推断
#CellCall要求输入带有特定命名规则（`Barcode_CellType`）的数据框
#as.matrix()将稀疏矩阵转为密集矩阵
#爆内存建议先进行降采样 (`subset(scRNA, downsample = ...)` )再运行

#提取 Counts 表达矩阵并转为 data.frame
counts_df <- as.data.frame(as.matrix(GetAssayData(scRNA, layer = "counts")))

#将计算好的 counts_df 保存到硬盘
saveRDS(counts_df, file = "counts_df_cellcall.rds")
#后续运行或在其他 Rmd 脚本中直接读取
#counts_df <- readRDS("counts_df_cellcall.rds")

#构造符合 CellCall 规范的列名 (去除可能引起正则解析错误的 - 和 .)
cell_ids <- colnames(scRNA)
cell_types <- scRNA$fine_celltype
new_colnames <- paste(cell_ids, cell_types, sep = "_")
new_colnames <- str_replace_all(new_colnames, "[-.]", "_") 
colnames(counts_df) <- new_colnames

#创建 CellCall 对象
test <- CreateNichConObject(
  data = counts_df,  #现在的 data 是 dataframe 格式      
  names.field = 4, 
  names.delim = "_", 
  source = "UMI", 
  scale.factor = 10^6, 
  Org = "Homo sapiens"
)

#推断通讯分数与通路激活 (耗时步骤)
#这个过程涉及 GSEA 计算和相关性分析，耗时可能较长（取决于细胞数量）
test <- TransCommuProfile(
  object = test,
  pValueCor = 0.05,      # 目标基因与 TF 相关性显著性阈值
  CorValue = 0.1,        # 相关系数阈值
  topTargetCor = 1,      # 保留 100% 过滤后的候选基因
  p.adjust = 0.05,       # GSEA 校正后 P 值阈值
  use.type = "median",   # 使用中位数代表细胞类型表达水平
  probs = 0.9,           # 设置表达百分位数
  method = "weighted",   # 加权计算下游激活得分（默认且推荐）
  IS_core = TRUE,        # 仅使用高置信度的核心 L-R 数据库
  Org = 'Homo sapiens'   # 必须与物种信息一致
)

#保存数据，后续画图时可以加载保存好的数据
saveRDS(test, file = "CellCall_Result.rds")

#绘制细胞通讯和弦图(Circos Plot)
#重新加载对象
test <- readRDS("CellCall_Result.rds")

#提取实际存在的活跃细胞类型
n <- test@data$expr_l_r_log2_scale
active_cells <- unique(unlist(strsplit(colnames(n), "-")))

#定义颜色字典 (根据实际亚群调整)
my_colors <- c(
  "RRhighduc" = "#b5591f", 
  "RRlowduc" = "#666867",
  "Acinar cells" = "#bcaad0", 
  "B cells" = "#f5b985",
  "Endothelial cells" = "#f4f097", 
  "Fibroblasts" = "#219573",
  "Myeloid cells" = "#7bc27d",
  "NK cells" = "#df1b78",
  "T cells" = "#32659f"
  )

#匹配并过滤出活跃细胞的颜色
cell_color_df <- data.frame(color = my_colors[active_cells], stringsAsFactors = FALSE)
rownames(cell_color_df) <- active_cells

#定义绘图排序 (确保 RRhigh 在关键位置)
my_order <- c("RRhighduc", "RRlowduc", "Acinar cells", "B cells", "Endothelial cells", "Fibroblasts", "Myeloid cells", "NK cells", "T cells")
my_order_fixed <- my_order[my_order %in% active_cells]
cell_color_df_fixed <- cell_color_df[my_order_fixed, , drop=FALSE]

#绘制并导出和弦图
ViewInterCircos(
  object = test, 
  font = 0.8, 
  cellColor = cell_color_df_fixed, 
  lrColor = c("#F16B6F", "#84B1ED"),
  arr.type = "big.arrow",
  arr.length = 0.04,
  trackhight1 = 0.05,            #稍微调低轨道高度
  slot = "expr_l_r_log2_scale",
  linkcolor.from.sender = TRUE,
  gap.degree = 1,                
  order.vector = my_order_fixed, 
  trackhight2 = 0.03, 
  track.margin2 = c(0.01, 0.1),  #稍微收缩边距
  DIY = FALSE
)

#绘制核心通讯方向的通路激活气泡图
#定义关注的核心通讯方向 (发送者-接收者)
target_pairs <- c(
  "RRhighduc-Myeloid cells",  
  "RRhighduc-Fibroblasts",
  "RRhighduc-RRlowduc",
  "RRhighduc-RRhighduc"
)

#保留数据中实际存在的配对
available_pairs <- intersect(target_pairs, colnames(n))

#超几何通路富集分析
pathway.hyper.list <- lapply(available_pairs, function(i){
  getHyperPathway(data = n, object = test, cella_cellb = i, Org = "Homo sapiens")
})

#整合数据并绘图
myPub.df <- getForBubble(pathway.hyper.list, cella_cellb = available_pairs)
p_fig8B <- plotBubble(myPub.df) + 
  theme_bw() + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", face = "bold"),
    axis.text.y = element_text(color = "black", face = "italic"),
    panel.grid = element_blank()
  ) +
  labs(title = "Activated Pathways in RRhighduc Communication")

print(p_fig8B)
ggsave("chatpathway.pdf", 
       plot = p_fig8B, 
       width = 6.6, 
       height = 6)

#绘制配受体 (L-R) 对通讯得分热图
#提取具体的配受体分子（如 VEGFA-KDR, EFNA3-EPHA2）
#定义分析的细胞通讯方向
target_cell_pairs <- c(
  "RRhighduc-RRhighduc",
  "RRhighduc-RRlowduc",
  "RRhighduc-Fibroblasts",
  "RRhighduc-Myeloid cells",
  "Fibroblasts-RRhighduc",
  "Myeloid cells-RRhighduc"
)

#矩阵过滤与转置
sub_mat <- n[, intersect(target_cell_pairs, colnames(n))]
#过滤掉通讯得分过低的噪音 L-R 对
sub_mat <- sub_mat[rowSums(sub_mat > 0.05) > 0, ]
plot_mat <- t(sub_mat) #转置：行=细胞对，列=L-R分子对

#提取平均通讯得分最高的前30个 L-R 对
mean_scores <- colMeans(plot_mat)
top_LR <- names(sort(mean_scores, decreasing = TRUE))[1:30]
sub_plot_mat <- plot_mat[, top_LR, drop = FALSE]

#使用 ComplexHeatmap 绘制热图
my_palette <- colorRampPalette(c("#4370ab", "#f6e9a3", "#cf3c31"))(100)
cell_size <- 6 #设定正方形单元格大小 (mm)

ht <- Heatmap(sub_plot_mat,
              #标签置顶与倾斜
              column_names_side = "top",
              column_names_rot = 45,          
              column_names_gp = gpar(fontsize = 9, fontface = "bold.italic"), 
              row_names_gp = gpar(fontsize = 10, fontface = "bold"),
              
              #禁用行列聚类，强制保持输入的顺序
              cluster_rows = FALSE,            
              cluster_columns = FALSE,         
              
              name = "NES",
              col = my_palette,
              
              #强制单元格为正方形
              width = unit(ncol(sub_plot_mat) * cell_size, "mm"), 
              height = unit(nrow(sub_plot_mat) * cell_size, "mm"),
              
              #绘制白色网格线
              rect_gp = gpar(col = "white", lwd = 0.5) 
)
ht
