rm(list = ls())

library(Seurat)
library(CytoTRACE2)
library(monocle3)
library(tidyverse)
library(ggplot2)
library(RColorBrewer)
library(ggpubr)
library(ggdist)
library(patchwork)

#读取数据与全局元数据
sce.duc <- readRDS("sce_duc.rds")

#查看分组结果
table(sce.duc$RR_group)

#CytoTRACE2细胞潜能预测
#利用CytoTRACE2预测单细胞的分化潜能（0代表完全分化，1代表全能）
cytotrace2_res <- cytotrace2(
  input = sce.duc,
  species = "human",
  is_seurat = TRUE,
  slot_type = "counts",
  batch_size = 15000,         # 设为大于总细胞数，强制整体处理
  smooth_batch_size = NULL,   # 利用大内存直接进行全矩阵平滑
  parallelize_models = TRUE,  # 保持模型并行
  parallelize_smoothing = FALSE, # 关闭平滑并行
  ncores = 4,                # 分配 4 核加速
  seed = 14
)

#准备绘图注释(对接 CytoTRACE2 自带绘图函数)
annotation <- data.frame(
  phenotype = cytotrace2_res@meta.data$RR_group, 
  row.names = rownames(cytotrace2_res@meta.data)
)

plots <- plotData(
  cytotrace2_result = cytotrace2_res,
  annotation = annotation,
  is_seurat = TRUE
)

#CytoTRACE潜能得分UMAP
p_A <- plots$CytoTRACE2_Relative_UMAP + 
  scale_color_gradientn(colors = rev(brewer.pal(11, "Spectral")), name = "Predicted\norder") +
  labs(title = "CytoTRACE", x = "Component 1", y = "Component 2") +
  theme_classic() +
  coord_fixed(ratio = 1)

#RR分组表型UMAP
p_B <- plots$Phenotype_UMAP + 
  scale_color_manual(values = c("RRhighduc" = "#8B1A1A", "RRlowduc" = "#473C8B")) +
  labs(title = "Phenotype", x = "Component 1", y = "Component 2") +
  theme_classic() +
  coord_fixed(ratio = 1)

#RR组间干性得分差异
plot_df <- cytotrace2_res@meta.data
plot_df$RR_group <- factor(plot_df$RR_group, levels = c("RRhighduc", "RRlowduc"))

p_C <- ggplot(plot_df, aes(x = RR_group, y = CytoTRACE2_Relative, fill = RR_group)) +
  geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.8) +
  stat_halfeye(adjust = 0.5, width = 0.5, .width = 0, justification = -0.4, point_colour = NA) +
  stat_compare_means(comparisons = list(c("RRhighduc", "RRlowduc")), label = "p.signif") +
  scale_fill_manual(values = c("RRhighduc" = "#f5d394", "RRlowduc" = "#a6cabe")) +
  scale_color_manual(values = c("RRhighduc" = "#f5d394", "RRlowduc" = "#a6cabe")) +
  labs(y = "CytoTRACE scores", x = "") +
  theme_classic() +
  theme(legend.position = "none", 
        axis.text.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12))

p_A
p_B
p_C
#拼图
final_plot <- p_A | p_B | p_C
print(final_plot)

#提取 CytoTRACE2 的绝对评分和相对评分
sce.duc$CytoTRACE2_Score <- cytotrace2_res$CytoTRACE2_Score

sce.duc$CytoTRACE2_Relative <- cytotrace2_res$CytoTRACE2_Relative

sce.duc$CytoTRACE2_Potency <- cytotrace2_res$CytoTRACE2_Potency

#保存更新后的上皮细胞对象
saveRDS(sce.duc, file = "sce_cytotrace.rds")

#monocle拟时序分析及可视化
library(tidyverse)
library(Seurat)
library(monocle)
library(ggplot2)
library(viridis)
library(scatterpie)
library(reshape2)
library(UCell)
library(msigdbr)
library(ggrastr)

#定义文献配色
pie_cols <- c("RRhighduc" = "#e9a713", "RRlowduc" = "#0f9884")
trend_colors <- c("RRhighduc" = "#18927f", "RRlowduc" = "#3e4e7a")

sce.duc <- readRDS("sce_cytotrace.rds")
#提取表达矩阵与元数据构建 CellDataSet
data_matrix <- as(as.matrix(GetAssayData(sce.duc, layer = "counts")), 'sparseMatrix')
pd <- new("AnnotatedDataFrame", data = sce.duc@meta.data)
fd <- new("AnnotatedDataFrame", data = data.frame(gene_short_name = rownames(data_matrix), row.names = rownames(data_matrix)))

Duc.cds <- newCellDataSet(data_matrix, phenoData = pd, featureData = fd, expressionFamily=negbinomial.size())

#运行Monocle2标准降维与轨迹推断流程
Duc.cds <- estimateSizeFactors(Duc.cds)
Duc.cds <- estimateDispersions(Duc.cds)
disp_table <- dispersionTable(Duc.cds)
unsup_clustering_genes <- subset(disp_table, mean_expression >= 0.1)
Duc.cds <- setOrderingFilter(Duc.cds, unsup_clustering_genes$gene_id)
Duc.cds <- reduceDimension(Duc.cds, max_components = 2, method = 'DDRTree')
Duc.cds <- orderCells(Duc.cds)


Duc.cds <- orderCells(Duc.cds, reverse = TRUE)


#利用CytoTRACE2_Relative得分寻找根节点(Root State)
find_root_state <- function(cds, scoring_col = "CytoTRACE2_Relative"){
  # 【关键修改】显式调用 Biobase::pData
  pdata <- Biobase::pData(cds) 
  
  state_means <- tapply(pdata[[scoring_col]], pdata$State, mean, na.rm = TRUE)
  return(as.numeric(names(which.max(state_means))))
}
my_root <- find_root_state(Duc.cds)
Duc.cds <- orderCells(Duc.cds, root_state = my_root) #重新校准拟时序方向

#提取Monocle2底层数据
#提取细胞二维坐标与元数据
data_df <- t(reducedDimS(Duc.cds)) %>% 
  as.data.frame() %>% 
  dplyr::select(Component_1 = 1, Component_2 = 2) %>% 
  tibble::rownames_to_column("cells") %>% 
  dplyr::mutate(
    State = Biobase::pData(Duc.cds)$State,
    Pseudotime = Biobase::pData(Duc.cds)$Pseudotime,
    RR_group = Biobase::pData(Duc.cds)$RR_group
  )

#提取纯黑色的轨迹骨架(Minimum Spanning Tree)
dp_mst <- minSpanningTree(Duc.cds)
reduced_dim_coords <- reducedDimK(Duc.cds)
ica_space_df <- Matrix::t(reduced_dim_coords) %>% 
  as.data.frame() %>% 
  select(prin_graph_dim_1 = 1, prin_graph_dim_2 = 2) %>% 
  mutate(sample_name = rownames(.), sample_state = rownames(.))

edge_df <- dp_mst %>% 
  igraph::as_data_frame() %>% 
  dplyr::select(source = "from", target = "to") %>% 
  
  #连接起点坐标，并强制使用 dplyr::rename
  dplyr::left_join(ica_space_df, by = c("source" = "sample_name")) %>% 
  dplyr::rename(source_prin_graph_dim_1 = prin_graph_dim_1, 
                source_prin_graph_dim_2 = prin_graph_dim_2) %>%
  
  #连接终点坐标，并强制使用 dplyr::rename
  dplyr::left_join(ica_space_df, by = c("target" = "sample_name")) %>%
  dplyr::rename(target_prin_graph_dim_1 = prin_graph_dim_1, 
                target_prin_graph_dim_2 = prin_graph_dim_2)

#打印看一下结果是否成功（应该会看到包含 source, target 以及四列坐标的数据框）
head(edge_df)

#准备饼图数据，强行指定使用 dplyr 包的函数防冲突
state_centers <- data_df %>% 
  dplyr::group_by(State) %>% 
  dplyr::summarise(X = mean(Component_1), Y = mean(Component_2))

state_props_wide <- data_df %>%
  dplyr::filter(State %in% c(1, 2, 3)) %>%
  dplyr::group_by(State, RR_group) %>%
  dplyr::summarise(count = dplyr::n(), .groups = 'drop') %>%
  dplyr::group_by(State) %>%
  dplyr::mutate(prop = count / sum(count)) %>%
  dplyr::select(-count) %>%
  tidyr::pivot_wider(names_from = RR_group, values_from = prop, values_fill = list(prop=0)) %>%
  dplyr::left_join(state_centers, by = "State") %>%
  #微调饼图坐标防止遮挡主轴
  dplyr::mutate(
    X_pie = dplyr::case_when(State == 1 ~ X - 1.5, State == 2 ~ X + 1.5, State == 3 ~ X + 1.0, TRUE ~ X),
    Y_pie = dplyr::case_when(State == 1 ~ Y + 1.5, State == 2 ~ Y - 1.5, State == 3 ~ Y + 2.0, TRUE ~ Y)
  )

#绘制拟时轨迹图
custom_theme <- theme_void() + theme(legend.position = "right", panel.background = element_rect(fill = "white", color = NA))

#拟时序渐变 + 纯黑骨架 + 饼图叠加
p_fig5D <- ggplot() + 
  geom_point_rast(data = data_df, aes(x = Component_1, y = Component_2, color = Pseudotime), size = 0.8) + 
  scale_color_viridis(option = "D", name = "Pseudotime") +
  geom_segment(data = edge_df, aes(x = source_prin_graph_dim_1, y = source_prin_graph_dim_2, 
                                   xend = target_prin_graph_dim_1, yend = target_prin_graph_dim_2), 
               linewidth = 1, linetype = "solid", color = "black", na.rm = TRUE) +
  geom_scatterpie(data = state_props_wide, aes(x = X_pie, y = Y_pie, group = State, r = 0.8), 
                  cols = c("RRhighduc", "RRlowduc"), color = "black", size = 0.3) +
  scale_fill_manual(values = pie_cols, name = "celltype") +
  custom_theme

print(p_fig5D)
#分组上色 + 纯黑骨架
p_fig5E1 <- ggplot() + 
  geom_point_rast(data = data_df, aes(x = Component_1, y = Component_2, color = RR_group), size = 0.8) + 
  scale_color_manual(values = trend_colors, name = "RR_group") +
  geom_segment(data = edge_df, aes(x = source_prin_graph_dim_1, y = source_prin_graph_dim_2, 
                                   xend = target_prin_graph_dim_1, yend = target_prin_graph_dim_2), 
               linewidth = 1, color = "black") +
  custom_theme

print(p_fig5E1)

#随拟时序显著变化的基因热图
library(dplyr)
library(viridis)
library(clusterProfiler)

#计算随拟时序变化的差异基因 
sig_genes <- differentialGeneTest(Duc.cds[unsup_clustering_genes$gene_id, ], 
                                  fullModelFormulaStr = "~sm.ns(Pseudotime)", 
                                  cores = 4) 

#提取显著性最高的前 10 个基因
#按 qval 升序排列，然后提取前 10 行的“行名”
sig_genes_sorted <- sig_genes[order(sig_genes$qval), ]
top_genes <- rownames(sig_genes_sorted)[1:13]

#定义颜色系
main_colors <- viridis(13, option = "D") 

p_fig5F <- plot_pseudotime_heatmap(
  Duc.cds[top_genes, ],
  num_clusters = 4,
  hmcols = main_colors,
  show_rownames = TRUE,
  cores = 1,
  return_heatmap = TRUE
)
dev.off()
print(p_fig5F)

#计算通路得分并绘制表达趋势平滑图
#获取 Hallmark 通路基因并使用 UCell 打分
#m_df <- msigdbr(species = "Homo sapiens", category = "H")
m_df <- read.gmt("GeneSet/h.all.v2026.1.Hs.symbols.gmt")
colnames(m_df) <- c("gs_name", "gene_symbol")
target_pathways <- c("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_APOPTOSIS", #上皮-间质转化与分化
                     'HALLMARK_G2M_CHECKPOINT', #细胞增殖与周期
                     'HALLMARK_KRAS_SIGNALING_UP', #肿瘤驱动
                     'HALLMARK_UV_RESPONSE_DN', 'HALLMARK_XENOBIOTIC_METABOLISM', 'HALLMARK_XENOBIOTIC_METABOLISM', #应激与代谢
                     'HALLMARK_INFLAMMATORY_RESPONSE', 'HALLMARK_INTERFERON_GAMMA_RESPONSE' #免疫与炎症
                     )

genes_list <- m_df %>% filter(gs_name %in% target_pathways) %>% {split(.$gene_symbol, f = .$gs_name)}

sce <- AddModuleScore_UCell(sce.duc, features = genes_list)
#把最初算出的干性得分 (RR) 也加进来作为其中一个面板
sce$RR_UCell <- sce$CytoTRACE2_Relative 

#将得分同步到 Monocle 的 pData 中
ucell_cols <- c(paste0(target_pathways, "_UCell"), "RR_UCell")
Biobase::pData(Duc.cds)[colnames(sce), ucell_cols] <- sce@meta.data[, ucell_cols]

#宽数据转长数据用于ggplot2分面绘图
data_g <- Biobase::pData(Duc.cds) %>% 
  dplyr::select(RR_group, Pseudotime, dplyr::all_of(ucell_cols)) %>% 
  tidyr::drop_na()

data_long_g <- reshape2::melt(data_g, id.vars = c("RR_group", "Pseudotime"), 
                              measure.vars = ucell_cols, variable.name = "Pathway", value.name = "Relative_expression") %>%
  #优化分面标题，去掉冗长的前后缀
  dplyr::mutate(Pathway = gsub("HALLMARK_|_UCell", "", Pathway)) %>%
  dplyr::mutate(Pathway = dplyr::case_match(Pathway, 
                                            "ANGIOGENESIS" ~ "ANG", "APOPTOSIS" ~ "APO",
                                            "DNA_REPAIR" ~ "DNA", "EPITHELIAL_MESENCHYMAL_TRANSITION" ~ "EMT",
                                            "PI3K_AKT_MTOR_SIGNALING" ~ "PI3K", "RR" ~ "RR", 
                                            .default = Pathway))

#绘制带有置信区间的GAM平滑曲线
p_fig5G <- ggplot(data_long_g, aes(x = Pseudotime, y = Relative_expression, color = RR_group)) +
  geom_smooth(aes(fill = RR_group), method = "gam", formula = y ~ s(x, bs = "cs"), size = 1.2, se = TRUE, alpha = 0.2) + 
  scale_color_manual(values = trend_colors) +
  scale_fill_manual(values = trend_colors) +
  facet_wrap(~Pathway, scales = "free_y", ncol = 3) + 
  labs(x = 'pseudotime', y = 'Relative expression') +
  theme(
    #设置整个面板（包括分面之间）的背景为灰色
    panel.background = element_rect(fill = "grey92", colour = NA),
    #设置主、次网格线为白色
    panel.grid.major = element_line(color = "white", linewidth = 0.5), 
    panel.grid.minor = element_line(color = "white", linewidth = 0.25), 
    #分面标题栏
    strip.background = element_rect(fill = "#E5E5E5", color = "white"),
    strip.text = element_text(color = 'black', size = 12, face = "bold"),
    #坐标轴文字和标题
    axis.text = element_text(color = 'black', size = 10),
    axis.title = element_text(color = 'black', size = 12, face = "bold"),
    legend.position = "right", 
    aspect.ratio = 0.8
  )
p_fig5G

#获取所有不重复的通路名称
pathways <- unique(data_long_g$Pathway)

#定义黄金比例 (宽 : 高 = 1.618 : 1)
base_height <- 4
base_width <- base_height * 1.618 

#开启循环，为每个通路单独画图并保存
for (pw in pathways) {
  
  #单独提取当前通路的数据
  df_sub <- subset(data_long_g, Pathway == pw)
  
  #绘制单张图
  p_single <- ggplot(df_sub, aes(x = Pseudotime, y = Relative_expression, color = RR_group)) +
    geom_smooth(aes(fill = RR_group), method = "gam", formula = y ~ s(x, bs = "cs"), size = 1.2, se = TRUE, alpha = 0.2) + 
    scale_color_manual(values = trend_colors) +
    scale_fill_manual(values = trend_colors) +
    #把原来的分面名改为这张单图的标题
    labs(x = 'pseudotime', y = 'Relative expression', title = pw) + 
    theme(
      #灰色底板 + 白色网格
      panel.background = element_rect(fill = "grey92", colour = NA),
      panel.grid.major = element_line(color = "white", linewidth = 0.5), 
      panel.grid.minor = element_line(color = "white", linewidth = 0.25), 
      
      #标题与坐标轴字体设置
      plot.title = element_text(color = 'black', size = 14, face = "bold", hjust = 0.5), # 标题居中
      axis.text = element_text(color = 'black', size = 10),
      axis.title = element_text(color = 'black', size = 12, face = "bold"),
      
      legend.position = "right"
    )
  
  #清理文件名可能包含的特殊符号（将空格或斜杠替换为下划线，防止保存报错）
  safe_pw_name <- gsub("[/ ]", "_", pw)
  file_name <- paste0("Pathway_", safe_pw_name, ".pdf")
  
  #保存图片，直接应用黄金比例尺寸
  ggsave(filename = file_name, plot = p_single, 
         width = base_width, height = base_height, units = "in", dpi = 300)
}
