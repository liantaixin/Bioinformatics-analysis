rm(list = ls())
setwd("E:/phD/分析模块/16s_sci_3/全球随机森林/")

#install.packages("ranger")
library(ranger)
library(dplyr)
library(tibble)
library(ggplot2)
library(patchwork)


dat <- read.csv("data3.csv", stringsAsFactors = FALSE, check.names = FALSE)
dat
variable_group <- tibble( Variable = 
                            c("As", "Cd", "Cr", "Cu",
                              "Ni", "Pb", "Zn", "Hg",
                              "TOC", "Temperature", "Longitude", 
                              "Latitude", "Regional types", "CPDOE"),
                          Group = c("1", "2", 
                                    "3", "4", "5", "6",
                                    "7", "8",
                                    "9", "10",
                                    "11", "12", 
                                    "13", "14"))

print(variable_group)
# Convert data types and clean missing values
categorical_variables <- c("Regional types", "CPDOE")
continuous_variables  <- c("As", "Cd", "Cr", "Cu",
                           "Ni", "Pb", "Zn", "Hg",
                           "TOC", "Temperature", "Longitude", 
                           "Latitude")

dat[categorical_variables] <- lapply(dat[categorical_variables], factor)
dat[continuous_variables]  <- lapply(dat[continuous_variables], as.numeric)
dat$CPDOE <- as.numeric(dat$CPDOE)

str(dat)
summary(dat)
# View the levels of categorical variables
lapply(dat[categorical_variables], levels)

# Check the number of missing values in each column
colSums(is.na(dat))

# Eliminate samples with missing values in the variables required for random forest analysis

analysis_variables <- c("CPDOE", continuous_variables, categorical_variables)
dat_rf <- dat %>% 
  select(all_of(analysis_variables)) %>% 
  na.omit()

#Build a random forest model
set.seed(1999)

rf <- ranger(formula = CPDOE ~ As + Cd + Cr + Cu + Ni + Pb + Zn + Hg + TOC + Temperature + Longitude + Latitude,
                  data = dat_rf, num.trees = 2000, mtry = 3, min.node.size = 5, importance = "permutation", respect.unordered.factors = "order", 
                  seed = 1999)


print(rf)


explained_variation <- rf$r.squared * 100
cat("(Explained variation) =", round(explained_variation, 1), "%\n")
cat("OOB (OOB prediction error) =", rf$prediction.error, "\n")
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
  left_join(variable_group, by = "Variable"
            ) %>% 
  arrange(desc(Relative_importance))

print(importance_dat)
cat("The sum of relative importance =", sum(importance_dat$Relative_importance), "%\n")

#Summarize the relative importance by variable group (for drawing stack diagrams/group contributions)

group_importance <- importance_dat %>%
  group_by(Variable) %>%
  summarise(Contribution = sum(Relative_importance), .groups = "drop") %>%
  mutate(Group = factor(Variable, levels = c("As", "Cd", "Cr", "Cu", "Ni", "Pb", "Zn", "Hg","TOC", "Temperature", "Longitude", "Latitude"))) %>%
  mutate(
    ymax = cumsum(Contribution),
    ymin = lag(ymax, default = 0),
    ymid = (ymin + ymax) / 2
  )

print(group_importance)


write.csv(importance_dat, "Fig_variable_importance.csv", row.names = FALSE)
write.csv(group_importance, "Fig_group_importance.csv", row.names = FALSE)

saveRDS(rf, "Fig_random_forest_model.rds")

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
#绘图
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

print(importance_dat %>% select(Variable, Group, Importance, Relative_importance))
print(group_importance %>%  select(Group, Contribution))

