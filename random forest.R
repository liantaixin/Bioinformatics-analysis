rm(list = ls())
setwd("E://phD/分析模块/16s_sci_3/全球随机森林/")

#install.packages("ranger")
if (!requireNamespace("ranger", quietly = TRUE)) install.packages("ranger")
library(ranger)
library(dplyr)
library(tibble)
library(ggplot2)
library(patchwork)

## 1. 读入 (当前数据为 GB18030 编码)
dat <- read.csv("data2all.csv", stringsAsFactors = FALSE,
                check.names = FALSE, fileEncoding = "GB18030")
names(dat) <- trimws(names(dat))
cat("读入:", nrow(dat), "行,", ncol(dat), "列\n")

# 数值清洗: 原始单元格含 <检出限、ND、问号分隔符、逗号小数点、尾部字母等
clean_num <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("\u2013|\u2014|\u2212", "-", x)
  miss <- x == "" | x == "-" |
    grepl("^(ND|BD|n/d|n\\.d\\.|n\\.r\\.|NA|<\\s*LOD)$", x, ignore.case = TRUE) |
    grepl("^<", x)
  x[miss] <- NA
  x <- gsub("[? ]", "", x)
  x <- gsub("[A-Za-z\u2030%]+$", "", x)
  x <- gsub(",([0-9]{3})($|[^0-9])", "\\1\\2", x)
  x <- sub(",", ".", x)
  x[grepl("\\..*\\.", x)] <- NA
  suppressWarnings(as.numeric(x))
}

## 2. 变量分组元数据
# 原数据的 "Regional types" 在当前 CSV 中不存在, 对应列为 "Regions";
# Group 直接用变量名, 才能与 group_colors 的命名向量正确匹配
variable_group <- tibble(Variable =
                          c("As", "Cd", "Cr", "Cu",
                            "Ni", "Pb", "Zn", "Hg",
                            "TOC", "Temperature", "Longitude",
                            "Latitude", "Regions", "CPDOE")) %>%
  mutate(Group = Variable)
print(variable_group)

categorical_variables <- c("Regions")   # 元数据用, 不进入 ranger 公式
continuous_variables  <- c("As", "Cd", "Cr", "Cu",
                           "Ni", "Pb", "Zn", "Hg",
                           "TOC", "Temperature", "Longitude",
                           "Latitude")

dat[continuous_variables] <- lapply(dat[continuous_variables], clean_num)
dat$CPDOE <- clean_num(dat$CPDOE)       # 直接转数值, 不经过 factor 再 as.numeric
dat$Regions <- factor(dat$Regions)

str(dat)
summary(dat)
cat("分类变量水平数: "); print(sapply(dat[categorical_variables], nlevels))
cat("各列缺失值数量: "); print(colSums(is.na(dat)))

## 3. 剔除分析所需变量中缺失的样本
analysis_variables <- c("CPDOE", continuous_variables)
dat_rf <- dat %>%
  select(all_of(analysis_variables)) %>%
  na.omit()
cat("随机森林建模样本:", nrow(dat_rf), "行\n")
cat("CPDOE 取值范围:", paste(range(dat_rf$CPDOE), collapse = " ~ "), "\n")

## 4. 构建随机森林模型
set.seed(1999)

rf <- ranger(formula = CPDOE ~ As + Cd + Cr + Cu + Ni + Pb + Zn + Hg + TOC + Temperature + Longitude + Latitude,
             data = dat_rf, num.trees = 2000, mtry = 3, min.node.size = 5,
             importance = "permutation", respect.unordered.factors = "order",
             seed = 1999)

print(rf)

# ranger 回归: r.squared 为 OOB R2, prediction.error 为 OOB MSE
explained_variation <- rf$r.squared * 100
cat("(Explained variation) =", round(explained_variation, 1), "%\n")
cat("OOB (OOB prediction error, MSE) =", rf$prediction.error, "\n")
cat("OOB (OOB R-squared) =", rf$r.squared, "\n")

importance_raw <- tibble(
  Variable = names(rf$variable.importance),
  Importance = as.numeric(rf$variable.importance)
)
print(importance_raw)

importance_dat <- importance_raw %>%
  mutate(
    Importance_plot = pmax(Importance, 0),
    Relative_importance = 100 * Importance_plot / sum(Importance_plot) ) %>%
  left_join(variable_group, by = "Variable") %>%
  arrange(desc(Relative_importance))
print(importance_dat)
cat("The sum of relative importance =", sum(importance_dat$Relative_importance), "%\n")

## 5. 按变量汇总相对贡献 (用于堆叠图)
# 显式按重要性顺序累积, 避免 dplyr 分组输出顺序不确定
group_importance <- importance_dat %>%
  arrange(desc(Relative_importance)) %>%
  transmute(
    Group = factor(Variable, levels = Variable),
    Contribution = Relative_importance ) %>%
  mutate(
    ymax = cumsum(Contribution),
    ymin = lag(ymax, default = 0),
    ymid = (ymin + ymax) / 2
  )
print(group_importance)

## 6. 保存结果
write.csv(importance_dat, "Fig_variable_importance.csv", row.names = FALSE)
write.csv(group_importance, "Fig_group_importance.csv", row.names = FALSE)
saveRDS(rf, "Fig_random_forest_model.rds")
writeLines(c(
  "=== 随机森林运行摘要 ===",
  sprintf("数据源: data2all.csv (GB18030), 原始 %d 行", nrow(dat)),
  sprintf("建模样本: %d 行 (分析变量无缺失)", nrow(dat_rf)),
  sprintf("预测变量: %d 个, num.trees = 2000, mtry = 3, min.node.size = 5",
          length(continuous_variables)),
  sprintf("importance = permutation, respect.unordered.factors = order, seed = 1999"),
  sprintf("OOB R-squared = %.6f (Explained variation = %.2f%%)",
          rf$r.squared, explained_variation),
  sprintf("OOB prediction error (MSE) = %.6f", rf$prediction.error)),
  "00_运行摘要.txt")

# 设置变量组的统一配色
group_colors <- c( "As" = "#58B89F",
                   "Ni" = "#FFA600",
                   "Longitude" = "#3A9EDB",
                   "TOC" = "#F0D329",
                   "Pb" = "#12B19F",
                   "Cu" = "#E0D329",
                   "Temperature" = "#A8B89F",
                   "Latitude" = "#FFCD00",
                   "Zn" = "#F1D329",
                   "Cd" = "#22B19F",
                   "Cr" = "#9FA600",
                   "Hg" = "#9A9EDB"
                   )

importance_dat <- importance_dat %>%
  mutate(Variable_label = factor(Variable, levels = rev(Variable)))

## 7. 绘图
xmax <- max(importance_dat$Relative_importance) * 1.20

p_variable <- ggplot(importance_dat, aes(x = Relative_importance, y = Variable_label, fill = Group)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f", Relative_importance)), hjust = 1.12, size = 4.0) +
  annotate("text", x = xmax * 0.96, y = 1,
           label = paste0("Explained variation : ", round(explained_variation), "%"),
           hjust = 1, size = 4.0) +
  scale_fill_manual(values = group_colors) +
  scale_x_continuous(limits = c(0, xmax), expand = c(0, 0)) +
  labs(x = "Relative importance for CPDOE", y = NULL) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(size = 11, color = "black"),
    axis.title.x = element_text(size = 13, margin = margin(t = 8)),
    axis.ticks.y = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.6),
    panel.border  = element_rect(color = "black", fill = NA, linewidth = 0.6)
  )

group_importance <- group_importance %>%
  mutate(Label = case_when( Group == "As" ~ paste0("As\n", sprintf("%.1f%%", Contribution)),
                            Group == "Ni" ~ paste0("Ni\n", sprintf("%.1f%%", Contribution)),
                            Group == "Longitude" ~ paste0("Longitude\n", sprintf("%.1f%%", Contribution)),
                            Group == "TOC" ~ paste0("TOC\n", sprintf("%.1f%%", Contribution)),
                            Group == "Pb" ~ paste0("Pb\n", sprintf("%.1f%%", Contribution)),
                            Group == "Cu" ~ paste0("Cu\n", sprintf("%.1f%%", Contribution)),
                            Group == "Temperature" ~ paste0("Temperature\n", sprintf("%.1f%%", Contribution)),
                            Group == "Latitude" ~ paste0("Latitude\n", sprintf("%.1f%%", Contribution)),
                            Group == "Zn" ~ paste0("Zn\n", sprintf("%.1f%%", Contribution)),
                            Group == "Cd" ~ paste0("Cd\n", sprintf("%.1f%%", Contribution)),
                            Group == "Cr" ~ paste0("Cr\n", sprintf("%.1f%%", Contribution)),
                            Group == "Hg" ~ paste0("Hg\n", sprintf("%.1f%%", Contribution))))

p_group <- ggplot(group_importance) +
  geom_rect(aes(xmin = 0.72, xmax = 1.28, ymin = ymin, ymax = ymax, fill = Group),
            color = "black", linewidth = 0.5) +
  geom_text(aes(x = 1, y = ymid, label = Label), size = 3.8, lineheight = 0.9) +
  scale_fill_manual(values = group_colors) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0.62, 1.38), expand = c(0, 0)) +
  labs(x = NULL, y = "Relative contribution to CPDOE") +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.title.y = element_text(size = 13, margin = margin(r = 8)),
    axis.line.y = element_line(color = "black", linewidth = 0.6)
  )

fig <- p_group + p_variable + plot_layout(widths = c(0.9, 2.7)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 20, face = "bold"))

print(fig)
ggsave("Fig_random_forest.pdf", fig, width = 12, height = 8, dpi = 300)
ggsave("Fig_random_forest.png", fig, width = 12, height = 8, dpi = 300)

print(importance_dat %>% select(Variable, Group, Importance, Relative_importance))
print(group_importance %>%  select(Group, Contribution))
