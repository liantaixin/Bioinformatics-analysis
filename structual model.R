
#install.packages("plspm")
rm(list=ls())
library(plspm)
library(ggplot2)
library(gridExtra)
library(dplyr)     # bind_rows / %>% / filter / left_join / arrange / mutate / select
setwd("E:/phD/分析模块/16s_sci_3/全球SEM模型/")

out_dir <- "E:/phD/分析模块/16s_sci_3/全球SEM模型/sem1_results"
dir.create(out_dir, showWarnings = FALSE)

## 配置区 ---------------------------------------------------------------
# 全部 15 个变量的完整案例太少, 模型无法估计; 按缺失情况取舍后可跑
# 可选组合见运行后输出的 "完整案例数对比.csv"
DROP_VARS <- c("PH", "DO", "fraction", "TOC")
BR <- 1000
set.seed(20261226)

## 1. 读入与清洗 ---------------------------------------------------------
data <- read.csv("data2all.csv", header = TRUE,
                 fileEncoding = "GB18030", check.names = FALSE)
names(data) <- trimws(names(data))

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

## 2. 沿用原来的块定义 ---------------------------------------------------
comdata <- list(CPDOE = "CPDOE",
                As = "As",
                Geo = c("Longitude", "Latitude"),
                Ni = "Ni",
                Cd = "Cd",
                Cu = "Cu",
                Pb = "Pb",
                Zn = "Zn",
                Hg = "Hg",
                TOC = "TOC",
                Temperature = "Temperature",
                fraction = "fraction",
                Salinity = "Salinity",
                PH = "PH",
                DO = "DO")
# 列名大小写不敏感对齐 (当前 CSV 中为 "Fraction")
nm <- names(data)
for (v in unique(unlist(comdata))) {
  hit <- which(tolower(nm) == tolower(v))
  if (length(hit) > 0) nm[hit[1]] <- v
}
names(data) <- nm
data_orig <- data     # 未清洗快照, 供末尾完整案例数对比使用

## 3. 路径关系 (沿用原来的设定; "Salinity (‰)" 在公式里非法, 改为 Salinity) ----
model_formulas <- list(
  CPDOE = ~ Geo + As + Ni + Cd + Cu + Pb + Zn + Hg + TOC + Temperature + fraction + Salinity + PH + DO,
  As   = ~ Geo + TOC + Temperature + fraction + Salinity + PH + DO,
  Ni   = ~ Geo + TOC + Temperature + fraction + Salinity + PH + DO,
  Cd   = ~ Geo + TOC + Temperature + fraction + Salinity + PH + DO,
  Cu   = ~ Geo + TOC + Temperature + fraction + Salinity + PH + DO,
  Pb   = ~ Geo + TOC + Temperature + fraction + Salinity + PH + DO,
  Zn   = ~ Geo + TOC + Temperature + fraction + Salinity + PH + DO,
  Hg   = ~ Geo + TOC + Temperature + fraction + Salinity + PH + DO,
  Temperature = ~ 1,
  Geo  = ~ 1
)

# plspm 要求 path_matrix 为下三角 (行=被解释, 列=解释),
# 且 blocks 顺序须与 LV 一致, 故按因果拓扑序排列
env_all <- c("TOC", "Temperature", "fraction", "Salinity", "PH", "DO")
met_all <- c("As", "Ni", "Cd", "Cu", "Pb", "Zn", "Hg")
env_keep <- setdiff(env_all, DROP_VARS)
met_keep <- setdiff(met_all, DROP_VARS)
latent_vars <- c("Geo", env_keep, met_keep, "CPDOE")
comdata <- comdata[latent_vars]

dat_path <- matrix(0, nrow = length(latent_vars), ncol = length(latent_vars),
                   dimnames = list(latent_vars, latent_vars))
for (end_var in names(model_formulas)) {
  rhs_vars <- setdiff(all.vars(model_formulas[[end_var]]), DROP_VARS)
  rhs_vars <- intersect(rhs_vars, latent_vars)
  dat_path[end_var, rhs_vars] <- 1
}
# 原写法 matrix(1,...) * lower.tri(...) 会得到饱和下三角, 与 model_formulas 无关
if (any(dat_path[upper.tri(dat_path)] != 0))
  stop("path_matrix 非下三角, 请检查 latent_vars 顺序")
print(dat_path)

## 4. 数值化 + 完整案例 ---------------------------------------------------
mvs <- unique(unlist(comdata))
for (v in mvs) data[[v]] <- clean_num(data[[v]])
# 建模前检查常数列, 避免 plspm 权重迭代出现 NA
zv <- mvs[vapply(data[, mvs], function(z) {
  vv <- var(z, na.rm = TRUE); !is.finite(vv) || vv < 1e-12
}, logical(1))]
if (length(zv) > 0) stop("建模子集中常数列: ", paste(zv, collapse = ", "),
                         "\n请调整 DROP_VARS 以扩大完整案例")
data <- data[complete.cases(data[, mvs]), ]
cat("建模样本:", nrow(data), "行; 潜变量:", length(latent_vars),
    "个; 直接路径:", sum(dat_path), "条\n")

dat_modes <- rep("A", length(latent_vars))   # 原 c("A", 7) 长度不等于块数, plspm 会报错

## 5. 运行 PLS-PM ---------------------------------------------------------
dat_pls <- plspm(data, dat_path, comdata, modes = dat_modes,
                 scaled = TRUE, boot.val = TRUE, br = BR)
summary(dat_pls)

tryCatch({
  pdf(file.path(out_dir, "sem1_内模型路径图.pdf"), width = 12, height = 9)
  innerplot(dat_pls, colpos = 'red', colneg = 'blue', show.values = TRUE,
            lcol = 'gray', box.lwd = 0)
}, error = function(e) cat("路径图生成失败:", conditionMessage(e), "\n"),
   finally = { if (identical(names(dev.cur()), "pdf")) dev.off() })

## 6. 提取路径系数 (保留原来的整理方式) ----------------------------------
inner_model <- dat_pls$inner_model
path_coefficients <- bind_rows(lapply(names(inner_model),
  function(name) {
    data.frame(Predictor = rownames(inner_model[[name]]),
              Response = name,
              Estimate = inner_model[[name]][, "Estimate"],
              StdError = inner_model[[name]][, "Std. Error"],
              tValue = inner_model[[name]][, "t value"],
              pValue = inner_model[[name]][, "Pr(>|t|)"])
  })) %>% filter(Predictor != "Intercept")

# dplyr 的 filter 不保留行名, 需显式取 inner_summary 的 rownames
r_squared <- data.frame(Response = rownames(dat_pls$inner_summary),
                        R2 = dat_pls$inner_summary$R2,
                        Type = dat_pls$inner_summary$Type) %>%
  filter(Type == "Endogenous") %>% select(Response, R2)

# bootstrap 显著性: plspm 的 boot$paths 只给 Original/Mean.Boot/Std.Error/95% CI, 无 p 值
bp <- as.data.frame(dat_pls$boot$paths)
bp$Path <- rownames(bp)
bp$boot_t <- bp$Original / bp$Std.Error
bp$boot_p <- 2 * pt(-abs(bp$boot_t), df = BR - 1)
bp$boot_p_adj <- p.adjust(bp$boot_p, method = "BH")
bp$boot_ci_sig <- !(bp$perc.025 <= 0 & bp$perc.975 >= 0)
bp <- bp[, c("Path", "Original", "Mean.Boot", "Std.Error",
             "perc.025", "perc.975", "boot_t", "boot_p", "boot_p_adj", "boot_ci_sig")]
names(bp) <- c("Path", "Estimate_boot", "Mean_Boot", "StdError_boot",
               "CI_low", "CI_high", "boot_t", "boot_p", "boot_p_adj", "CI_sig")

path_coefficients$Path <- paste(path_coefficients$Predictor, "->", path_coefficients$Response)
path_coefficients <- path_coefficients %>%
  left_join(bp, by = "Path") %>%
  left_join(r_squared, by = "Response") %>%
  arrange(Response, Predictor) %>%
  mutate(Significance = ifelse(boot_p_adj < 0.001, "***",
                        ifelse(boot_p_adj < 0.01, "**",
                        ifelse(boot_p_adj < 0.05, "*",
                        ifelse(boot_p_adj < 0.1, ".", "ns")))))
print(path_coefficients)
write.csv(path_coefficients, file = file.path(out_dir, "path_coefficients2.csv"),
          row.names = FALSE)

## 7. 直接/间接效应占比 (原 data.matrix 会把数值列强制成字符, 这里保持数值型)
eff <- dat_pls$effects
eff$relationships <- as.character(eff$relationships)
eff$direct_pct   <- ifelse(abs(eff$total) > 1e-8, 100 * eff$direct / eff$total, NA)
eff$indirect_pct <- ifelse(abs(eff$total) > 1e-8, 100 * eff$indirect / eff$total, NA)
eff$pct_note <- ifelse(is.na(eff$direct_pct), "total_effect_near_zero",
                ifelse(eff$direct * eff$indirect < 0,
                       "opposite_signs_suppression_pct_not_a_share", ""))
te <- as.data.frame(dat_pls$boot$total.efs)
te$Path <- rownames(te)
te$total_t <- te$Original / te$Std.Error
te$total_p <- 2 * pt(-abs(te$total_t), df = BR - 1)
te$total_ci_sig <- !(te$perc.025 <= 0 & te$perc.975 >= 0)
eff <- eff %>% left_join(te[, c("Path", "total_p", "total_ci_sig")],
                         by = c("relationships" = "Path"))

# 间接效应显著性: plspm 的 boot 不提供, 用 plspm.fit 自定义重抽样
eff_ind <- function(Path) {
  d <- nrow(Path); Pk <- diag(d); tot <- matrix(0, d, d)
  for (t in seq_len(d - 1)) { Pk <- Pk %*% Path; tot <- tot + Pk }
  tot - Path
}
idx <- which(lower.tri(dat_path), arr.ind = TRUE)
eff_labels <- paste(latent_vars[idx[, "col"]], "->", latent_vars[idx[, "row"]])
stopifnot(identical(eff_labels, eff$relationships))
set.seed(20261227)
IND <- matrix(NA_real_, BR, length(eff_labels))
for (b in seq_len(BR)) {
  ii <- sample.int(nrow(data), nrow(data), replace = TRUE)
  fb <- try(plspm.fit(data[ii, , drop = FALSE], dat_path, comdata, dat_modes,
                      scaled = TRUE), silent = TRUE)
  if (inherits(fb, "try-error")) next
  IND[b, ] <- eff_ind(fb$path_coefs)[idx]
}
IND <- IND[complete.cases(IND), , drop = FALSE]
ind_se <- apply(IND, 2, sd)
eff$indirect_t <- eff$indirect / ind_se
eff$indirect_p <- 2 * pt(-abs(eff$indirect_t), df = nrow(IND) - 1)
eff$indirect_ci_low  <- apply(IND, 2, quantile, 0.025, names = FALSE)
eff$indirect_ci_high <- apply(IND, 2, quantile, 0.975, names = FALSE)
eff$indirect_sig <- !(eff$indirect_ci_low <= 0 & eff$indirect_ci_high >= 0)
write.csv(eff, file = file.path(out_dir, "effects.csv"), row.names = FALSE)

## 8. 其他结果 ------------------------------------------------------------
write.csv(as.data.frame(dat_pls$inner_summary),
          file.path(out_dir, "inner_summary.csv"), row.names = TRUE)
write.csv(as.data.frame(dat_pls$outer_model),
          file.path(out_dir, "outer_model.csv"), row.names = FALSE)
write.csv(as.data.frame(dat_pls$unidim),
          file.path(out_dir, "unidim.csv"), row.names = TRUE)
gof_tab <- data.frame(GoF = dat_pls$gof, n_obs = nrow(data),
                      n_paths = sum(dat_path), n_LV = length(latent_vars))
write.csv(gof_tab, file.path(out_dir, "gof.csv"), row.names = FALSE)

# 不同 DROP_VARS 组合的完整案例数, 供切换配置时参考
all_mvs <- unique(unlist(list(CPDOE="CPDOE", As="As",
  Geo=c("Longitude","Latitude"), Ni="Ni", Cd="Cd", Cu="Cu", Pb="Pb", Zn="Zn",
  Hg="Hg", TOC="TOC", Temperature="Temperature", fraction="fraction",
  Salinity="Salinity", PH="PH", DO="DO")))
combos <- list(
  "无"                       = character(0),
  "PH,DO"                    = c("PH","DO"),
  "PH,DO,fraction"           = c("PH","DO","fraction"),
  "PH,DO,fraction,TOC"       = c("PH","DO","fraction","TOC"),
  "PH,DO,fraction,TOC,Hg"    = c("PH","DO","fraction","TOC","Hg"))
clean_all <- as.data.frame(lapply(all_mvs, function(v) clean_num(data_orig[[v]])))
names(clean_all) <- all_mvs
case_tab <- do.call(rbind, lapply(names(combos), function(k) {
  drop <- combos[[k]]
  ev <- setdiff(env_all, drop); mt <- setdiff(met_all, drop)
  uv <- c("Longitude","Latitude", ev, mt, "CPDOE")
  uv <- intersect(uv, all_mvs)
  npath <- length(mt) * (1 + length(ev)) + 1 + length(ev) + length(mt)
  data.frame(DROP_VARS = k,
             n_complete = sum(complete.cases(clean_all[, uv, drop = FALSE])),
             n_paths = npath, stringsAsFactors = FALSE)
}))
write.csv(case_tab, file.path(out_dir, "完整案例数对比.csv"), row.names = FALSE)

cat("GoF =", dat_pls$gof, "\n")
cat("结果输出:", out_dir, "\n")

