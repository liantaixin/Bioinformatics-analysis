
#清理环境
rm(list=ls())
setwd("E:/phD/16S重新分析/RDA分析/")


# 定义所需包
required_packages <- c("vegan", "ggplot2", "ggpubr", "ggrepel", "rdacca.hp", "psych", "reshape2")
# 检查安装并加载包
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(char = required_packages, install = TRUE)
# 仅展示已安装并加载的指定包
(loaded_packages <- intersect(required_packages, loadedNamespaces()))

# 读取数据
path_otu  <- "otus.txt"
path_meta <- "group.txt"
path_env  <- "env.txt"


otu <- read.table(path_otu, header = TRUE, row.names = 1, sep = "\t")
otu <- data.frame(t(otu))

# 读入分组数据（metadata）
metadata <- read.table(path_meta, header = TRUE, row.names = 1, sep = "\t")
head(metadata)
env <- read.table(path_env, header = TRUE, row.names = 1, sep = "\t")
head(env)
summary(env)
# 缺失值处理
env = na.omit(env)
env[is.na(env)] <- 0

# 检查样本一致性
if (!all(rownames(otu) == rownames(metadata)) || !all(rownames(otu) == rownames(env))) {
  stop("OTU, metadata, and env data must have the same sample names and order.")
} else {
  print("All match well")
}
set.seed(199)

# 对 OTU 数据进行 Hellinger 转换
sampledata <- decostand(otu, method = "hellinger")

# 执行冗余分析
rda_model <- rda(sampledata ~ ., data = env)

# 提取解释的变异比例
constrained_var <- sum(eigenvals(rda_model, constrained = TRUE))  # 约束变异
total_var <- sum(eigenvals(rda_model))  # 总变异
rda1 <- round(eigenvals(rda_model, constrained = TRUE)[1] / total_var * 100, 2)  # RDA1 的变异解释率
rda2 <- round(eigenvals(rda_model, constrained = TRUE)[2] / total_var * 100, 2)  # RDA2 的变异解释率

# 提取样本得分和环境因子得分
sample_scores <- as.data.frame(scores(rda_model, display = "sites", scaling = 2))  # 样本得分
env_scores <- as.data.frame(scores(rda_model, display = "bp", scaling = 2))  # 环境因子得分

# 添加样本分组信息
sample_scores$group <- metadata$Group

# 自定义颜色向量（根据分组数量动态调整颜色）
unique_groups <- unique(sample_scores$group)
col <- scales::hue_pal()(length(unique_groups))  # 动态生成颜色




# 绘图
library(ggplot2)
library(ggrepel)

###绘图模板1#####
P1 <- ggplot(sample_scores, aes(RDA1, RDA2)) + 
  # 样本点
  geom_point(aes(fill = group, color = group), size = 5, shape = 21) +
  scale_fill_manual(values = col) +
  scale_color_manual(values = col) +
  
  # 添加 RDA 轴标签
  xlab(paste("RDA1 (", rda1, "%)", sep = "")) +
  ylab(paste("RDA2 (", rda2, "%)", sep = "")) +
  
  # 环境因子箭头
  geom_segment(data = env_scores, aes(x = 0, y = 0, xend = env_scores[, 1], yend = env_scores[, 2]), 
               color = "black", size = 0.5, arrow = arrow(angle = 30, length = unit(0.3, "cm"))) +
  
  # 添加环境因子标签
  geom_text_repel(data = env_scores, aes(x = env_scores[, 1], y = env_scores[, 2], label = rownames(env_scores)),
                  size = 5, segment.color = "black") +
  
  # 添加参考线
  geom_vline(aes(xintercept = 0), linetype = "dotted") +
  geom_hline(aes(yintercept = 0), linetype = "dotted") +
  
  # 设置坐标轴封闭并等比例
  coord_fixed() +
  
  # 设置主题美化
  theme_classic(base_size = 15) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 1),  # 添加边框
    axis.line = element_blank(),  # 去掉默认的轴线
    axis.ticks = element_line(color = "black"),  # 自定义刻度线
    axis.text = element_text(size = 12, color = "black"),  # 坐标轴刻度文字
    axis.title = element_text(size = 14, face = "bold")  # 坐标轴标题
  )

P1
ggsave(plot = P1,  "RDA-1.png", width=8, height=6, dpi = 300)


####绘图模板2###
P2 <- ggplot(sample_scores, aes(RDA1, RDA2)) + 
  # 样本点
  geom_point(aes(fill = group, color = group), size = 5, shape = 21) +
  scale_fill_manual(values = col) +
  scale_color_manual(values = col) +
  
  # 凸包显示组间差异
  stat_chull(data = sample_scores, geom = "polygon", aes(group = group, color = group, fill = group), 
             alpha = 0.1, show.legend = FALSE) +
  
  # 添加 RDA 轴标签
  xlab(paste("RDA1 (", rda1, "%)", sep = "")) +
  ylab(paste("RDA2 (", rda2, "%)", sep = "")) +
  
  # 环境因子箭头
  geom_segment(data = env_scores, aes(x = 0, y = 0, xend = env_scores[, 1], yend = env_scores[, 2]), 
               color = "black", size = 1, arrow = arrow(angle = 30, length = unit(0.3, "cm"))) +
  
  # 添加环境因子标签
  geom_text_repel(data = env_scores, aes(x = env_scores[, 1], y = env_scores[, 2], label = rownames(env_scores)),
                  size = 5, segment.color = "black") +
  
  # 添加参考线
  geom_vline(aes(xintercept = 0), linetype = "dotted") +
  geom_hline(aes(yintercept = 0), linetype = "dotted") +
  
  # 设置坐标轴封闭并等比例
  coord_fixed() +
  
  # 设置主题美化，确保四个轴封闭
  theme_classic(base_size = 15) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 1),  # 添加边框
    axis.line = element_blank(),  # 去掉默认的轴线
    axis.ticks = element_line(color = "black"),  # 自定义刻度线
    axis.text = element_text(size = 12, color = "black"),  # 坐标轴刻度文字
    axis.title = element_text(size = 14, face = "bold")  # 坐标轴标题
  )
P2
ggsave(plot = P2,  "RDA-2.png", width=8, height=6, dpi = 300)

####绘图模板3###
# 计算每组的质心（平均坐标）
group_means <- aggregate(cbind(RDA1, RDA2) ~ group, data = sample_scores, FUN = mean)

P3 <- ggplot(sample_scores, aes(RDA1, RDA2)) + 
  # 样本点
  geom_point(aes(fill = group, color = group), size = 5, shape = 21) +
  scale_fill_manual(values = col) +
  scale_color_manual(values = col) +
  # 从样本点到组质心的连线（不显示质心）
  geom_segment(data = merge(sample_scores, group_means, by = "group", suffixes = c("", ".mean")), 
               aes(x = RDA1, y = RDA2, xend = RDA1.mean, yend = RDA2.mean, color = group),
               size = 0.8, linetype = "dotted") +
  # 凸包显示组间差异
  #stat_chull(data = sample_scores, geom = "polygon", aes(group = group, color = group, fill = group), 
  #           alpha = 0.1, show.legend = FALSE) +
  
  # 添加 RDA 轴标签
  xlab(paste("RDA1 (", rda1, "%)", sep = "")) +
  ylab(paste("RDA2 (", rda2, "%)", sep = "")) +
  
  # 环境因子箭头
  geom_segment(data = env_scores, aes(x = 0, y = 0, xend = env_scores[, 1], yend = env_scores[, 2]), 
               color = "black", size = 1, arrow = arrow(angle = 30, length = unit(0.3, "cm"))) +
  
  # 添加环境因子标签
  geom_text_repel(data = env_scores, aes(x = env_scores[, 1], y = env_scores[, 2], label = rownames(env_scores)),
                  size = 5, segment.color = "black") +
  
  # 添加参考线
  geom_vline(aes(xintercept = 0), linetype = "dotted") +
  geom_hline(aes(yintercept = 0), linetype = "dotted") +
  
  # 设置坐标轴封闭并等比例
  coord_fixed() +
  
  # 设置主题美化，确保四个轴封闭
  theme_classic(base_size = 15) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 1),  # 添加边框
    axis.line = element_blank(),  # 去掉默认的轴线
    axis.ticks = element_line(color = "black"),  # 自定义刻度线
    axis.text = element_text(size = 12, color = "black"),  # 坐标轴刻度文字
    axis.title = element_text(size = 14, face = "bold")  # 坐标轴标题
  )
P3
ggsave(plot = P3,  "RDA-3.png", width=8, height=6, dpi = 300)



####模板4############
P4 <- ggplot(sample_scores, aes(RDA1, RDA2)) + 
  # 样本点
  geom_point(aes(fill = group, color = group), size = 4, shape = 21, alpha = 0.7) +
  scale_fill_manual(values = col) +
  scale_color_manual(values = col) +
  
  # 分组椭圆（带底色填充）
  stat_ellipse(aes(group = group, fill = group), type = "norm", geom = "polygon", alpha = 0.2, color = NA) +
  
  # 环境因子箭头
  geom_segment(data = env_scores, aes(x = 0, y = 0, xend = env_scores[, 1], yend = env_scores[, 2]),
               color = "black", size = 0.5, arrow = arrow(angle = 30, length = unit(0.4, "cm"))) +
  # 环境因子标签
  geom_text_repel(data = env_scores, aes(x = env_scores[, 1], y = env_scores[, 2], label = rownames(env_scores)),
                  size = 5, color = "black", segment.color = "gray50") +
  
  # 添加参考线
  geom_vline(aes(xintercept = 0), linetype = "dotted", size = 0.8) +
  geom_hline(aes(yintercept = 0), linetype = "dotted", size = 0.8) +
  
  # 添加 RDA 轴标签
  xlab(paste("RDA1 (", rda1, "%)", sep = "")) +
  ylab(paste("RDA2 (", rda2, "%)", sep = "")) +
  
  # 设置坐标轴比例，让 x 轴更宽
  coord_fixed(ratio = 1 / 2) +  # 调整比例，1:1.5 表示 x 轴是 y 轴的 1.5 倍
  
  
  # 美化主题
  # 设置主题美化，确保四个轴封闭
  theme_classic(base_size = 15) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 1),  # 添加边框
    axis.line = element_blank(),  # 去掉默认的轴线
    axis.ticks = element_line(color = "black"),  # 自定义刻度线
    axis.text = element_text(size = 12, color = "black"),  # 坐标轴刻度文字
    axis.title = element_text(size = 14, face = "bold")  # 坐标轴标题
  )

# 显示图形
P4
ggsave(plot = P4,  "RDA-4.png", width=8, height=6, dpi = 300)
