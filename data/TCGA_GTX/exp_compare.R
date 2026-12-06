rm(list = ls())
load("Pancreas.Rdata")

library(ggplot2)
library(edgeR)
library(ggpubr)

#准备数据
dat_vis <- log2(cpm(exp) + 1)

plot_data <- data.frame(
  Expression = dat_vis["PPL", ],
  Group = as.factor(Group)
)

#配色
nature_colors <- c("#0072B2", "#D55E00") 

#绘图
p_ppl <- ggplot(plot_data, aes(x = Group, y = Expression, fill = Group)) +
  geom_violin(alpha = 0.6, scale = "width", trim = TRUE) +
  geom_boxplot(width = 0.15, fill = "white", alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.5, color = "black") +
  
  #添加显著性标记
  stat_compare_means(
    method = "wilcox.test", 
    label = "p.signif", 
    #tip.length = 0可以去掉横线两端的小竖线，让标记更简洁地悬浮在中间
    tip.length = 0, 
    #手动微调高度，确保在两个小提琴图中间且不被遮挡
    label.y = max(plot_data$Expression) * 1.05 
  ) +
  
  scale_fill_manual(values = nature_colors) +
  labs(
    title = "PPL Expression in Pancreatic Cancer",
    subtitle = "Tumor vs. Normal Tissues",
    x = "Group",
    y = "Log2(CPM + 1)"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_line(color = "gray90")
  )

print(p_ppl)

ggsave("gene_exp_compare.pdf", p_ppl, width = 5, height = 5)
