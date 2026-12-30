
rm(list=ls())
setwd("E:/phD/分析模块/16s_sci_3/Meta分析/")

if (!requireNamespace("meta", quietly = TRUE)) install.packages("meta")
library(meta)

## =============================================================================
## 敏感性分析（meta 包, SMD）
## 原代码的问题：
##   1) 读 data2.csv, 但目录里只有 data2all.csv (GB18030)
##   2) 引用 study / year / SST 列, 当前数据都没有
##   3) metacont() 的 6 个参数是 n.e/mean.e/sd.e/n.c/mean.c/sd.c
##      (实验组与对照组的样本量、均值、标准差), 不是 6 个金属浓度列,
##      把 As, Cd, Cr, Cu, Ni, SST 直接传进去在方法上不成立
## 因此按当前数据重新构造研究级的两组统计量, 再做敏感性分析。
## =============================================================================

## ---------- 0. 配置区（关键假设，可按需修改） ----------
DATA_FILE     <- "data2all.csv"
FILE_ENC      <- "GB18030"
STUDY_VAR     <- "Regional types"   # 研究/亚组单位：20 个区域类型
GROUP_VAR     <- "CPDOE"            # 分组依据
GROUP_CUT     <- 0                  # CPDOE > 0 为实验组(e), = 0 为对照组(c)
OUTCOME_VAR   <- "As"               # 效应量对应的连续变量（原代码第一个列为 As）
LOG_OUTCOME   <- TRUE               # 浓度右偏, 做 ln(x+1) 变换
BIAS_METHOD   <- "Egger"           # 漏斗图不对称检验; SMD 更宜改为 "Pustejovsky"
EXCLUDE_STUDY <- NULL               # 指定要排除的研究名; NULL = 自动选样本量最大的研究
OUT_DIR       <- getwd()
## 说明: Egger 回归对 SMD 存在已知偏倚 (SMD 与其标准误并非独立),
##       Pustejovsky & Rodgers (2019) 的检验专为 SMD 设计, meta 包同样支持;
##       如需更严谨的发表偏倚判断, 把 BIAS_METHOD 改为 "Pustejovsky" 重跑。

## ---------- 1. 读入与清洗 ----------
clean_num <- function(v) {
  v <- trimws(as.character(v))
  v[is.na(v)] <- ""            # 避免 NA 进入逻辑下标导致赋值报错
  v <- gsub("\u2013|\u2014|\u2212", "-", v)
  miss <- v == "" | v == "-" |
    grepl("^(ND|BD|n/d|n\\.d\\.|n\\.r\\.|NA|<\\s*LOD)$", v, ignore.case = TRUE) |
    grepl("^<", v)
  v[miss] <- NA
  v <- gsub("[? ]", "", v)
  v <- gsub("[A-Za-z\u2030%]+$", "", v)
  v <- gsub(",([0-9]{3})($|[^0-9])", "\\1\\2", v)
  v <- sub(",", ".", v)
  v[grepl("\\..*\\.", v)] <- NA
  suppressWarnings(as.numeric(v))
}

md <- read.csv(DATA_FILE, fileEncoding = FILE_ENC,
               check.names = FALSE, stringsAsFactors = FALSE)
names(md) <- trimws(names(md))
cat("读入:", nrow(md), "行,", ncol(md), "列\n")

need <- unique(c(STUDY_VAR, GROUP_VAR, OUTCOME_VAR))
if (!all(need %in% names(md)))
  stop("缺少列: ", paste(setdiff(need, names(md)), collapse = ", "))

dat <- data.frame(
  studlab = trimws(as.character(md[[STUDY_VAR]])),
  grp     = clean_num(md[[GROUP_VAR]]),
  y       = clean_num(md[[OUTCOME_VAR]]),
  stringsAsFactors = FALSE
)
if (LOG_OUTCOME) dat$y <- log1p(dat$y)
dat <- dat[!is.na(dat$studlab) & !is.na(dat$grp) & !is.na(dat$y), ]
cat("有效观测:", nrow(dat), " 研究数:", length(unique(dat$studlab)), "\n")

## ---------- 2. 构造研究级两组统计量 ----------
# 实验组 e = GROUP_VAR > GROUP_CUT；对照组 c = 其余
agg <- do.call(rbind, lapply(split(dat, dat$studlab), function(g) {
  e <- g[g$grp >  GROUP_CUT, ]
  c <- g[g$grp <= GROUP_CUT, ]
  if (nrow(e) < 2 || nrow(c) < 2) return(NULL)
  sde <- sd(e$y); sdc <- sd(c$y)
  if (!is.finite(sde) || !is.finite(sdc) || sde <= 0 || sdc <= 0) return(NULL)
  data.frame(studlab = g$studlab[1],
             n.e = nrow(e), mean.e = mean(e$y), sd.e = sde,
             n.c = nrow(c), mean.c = mean(c$y), sd.c = sdc,
             stringsAsFactors = FALSE)
}))
rownames(agg) <- NULL
cat("可纳入 meta 分析的研究数:", nrow(agg), "\n")
if (nrow(agg) < 3) stop("有效研究数不足 3 个, 无法做敏感性分析")
write.csv(agg, file.path(OUT_DIR, "Sens_study_level.csv"), row.names = FALSE)

## ---------- 3. 主模型 ----------
mod <- metacont(n.e, mean.e, sd.e, n.c, mean.c, sd.c,
                sm = "SMD", studlab = studlab, data = agg)
summary(mod)
writeLines(capture.output(summary(mod)),
           file.path(OUT_DIR, "Sens_main_summary.txt"))

# 固定效应与随机效应对比（模型设定敏感性）
cmp <- function(tag, obj) {
  data.frame(model = tag,
             TE = unname(obj$TE.pooled),
             seTE = unname(obj$seTE.pooled),
             lower = unname(obj$lower.pooled),
             upper = unname(obj$upper.pooled),
             pval = unname(obj$pval.pooled),
             stringsAsFactors = FALSE)
}
mod_common <- tryCatch(
  metacont(n.e, mean.e, sd.e, n.c, mean.c, sd.c,
           sm = "SMD", studlab = studlab, data = agg,
           common = TRUE, random = FALSE),
  error = function(e) NULL)
model_cmp <- tryCatch(
  rbind(cmp("common", mod_common), cmp("random", mod)),
  error = function(e) NULL)
if (!is.null(model_cmp))
  write.csv(model_cmp, file.path(OUT_DIR, "Sens_model_comparison.csv"), row.names = FALSE)

## ---------- 4. 漏斗图与 Egger 检验 ----------
pdf(file.path(OUT_DIR, "Fig_funnel.pdf"), width = 7, height = 6)
funnel(mod)
dev.off()
eg <- tryCatch(metabias(mod, method.bias = BIAS_METHOD),
               error = function(e) NULL)
# k < k.min(默认 10) 时 metabias 不做检验, 返回对象没有 pval
egger_p <- if (is.null(eg) || is.null(eg$pval)) NA_real_ else as.numeric(eg$pval)
cat(BIAS_METHOD, "检验 p =", egger_p, "\n")

pdf(file.path(OUT_DIR, "Fig_forest_main.pdf"), width = 9, height = 8)
forest(mod)
dev.off()

## ---------- 5. 留一法敏感性分析（核心） ----------
inf <- metainf(mod, pooled = "random")
inf_tab <- data.frame(
  omitted_study = inf$studlab,
  TE = unname(inf$TE), seTE = unname(inf$seTE),
  lower = unname(inf$lower), upper = unname(inf$upper),
  pval = unname(inf$pval), I2 = unname(inf$I2), k = unname(inf$k),
  stringsAsFactors = FALSE
)
write.csv(inf_tab, file.path(OUT_DIR, "Sens_leave_one_out.csv"), row.names = FALSE)
pdf(file.path(OUT_DIR, "Fig_forest_leave_one_out.pdf"), width = 9, height = 8)
forest(inf)
dev.off()
cat("留一法合并效应范围:", paste(round(range(inf_tab$TE), 4), collapse = " ~ "), "\n")

## ---------- 6. 排除特定研究（原代码 exclude 的等价实现） ----------
if (is.null(EXCLUDE_STUDY)) {
  ex_id <- which.max(agg$n.e + agg$n.c)
  EXCLUDE_STUDY <- as.character(agg$studlab[ex_id])
} else {
  ex_id <- which(as.character(agg$studlab) == EXCLUDE_STUDY)
  if (length(ex_id) == 0) stop("找不到要排除的研究: ", EXCLUDE_STUDY)
}
mod2 <- metacont(n.e, mean.e, sd.e, n.c, mean.c, sd.c,
                 sm = "SMD", studlab = studlab, data = agg,
                 exclude = ex_id)
summary(mod2)
writeLines(capture.output(summary(mod2)),
           file.path(OUT_DIR, "Sens_exclude_study.txt"))
cat("已排除研究:", EXCLUDE_STUDY, "\n")

## ---------- 7. 运行摘要 ----------
writeLines(c(
  "=== 敏感性分析运行摘要 ===",
  sprintf("数据源: %s (编码 %s), 原始 %d 行", DATA_FILE, FILE_ENC, nrow(md)),
  sprintf("有效观测: %d 行; 可纳入研究: %d 个", nrow(dat), nrow(agg)),
  sprintf("研究单位: %s; 分组: %s > %s 为实验组, 其余为对照组",
          STUDY_VAR, GROUP_VAR, GROUP_CUT),
  sprintf("结局变量: %s (log1p = %s); 效应量: SMD (Hedges g)",
          OUTCOME_VAR, LOG_OUTCOME),
  sprintf("%s 检验 p = %.6g", BIAS_METHOD, egger_p),
  sprintf("留一法合并效应范围: %.4f ~ %.4f",
          min(inf_tab$TE), max(inf_tab$TE)),
  sprintf("排除研究: %s (样本量最大)", EXCLUDE_STUDY),
  "",
  "输出文件:",
  "  Sens_main_summary.txt / Sens_exclude_study.txt  主模型与排除研究后的完整结果",
  "  Sens_study_level.csv          各研究两组的 n/mean/sd",
  "  Sens_leave_one_out.csv        留一法（每次剔除一个研究）的合并效应",
  "  Sens_model_comparison.csv     固定效应 vs 随机效应",
  "  Fig_funnel.pdf / Fig_forest_main.pdf / Fig_forest_leave_one_out.pdf",
  "",
  "方法学说明:",
  "  1. 原代码把 6 个金属浓度列当作 metacont 的 6 个统计量参数, 方法上不成立;",
  "     metacont 需要实验组与对照组各自的 n/mean/sd, 本脚本按配置区假设重新构造。",
  "  2. 敏感性分析以 metainf() 留一法为主, 辅以固定/随机模型对比与排除特定研究。",
  "  3. 漏斗图不对称检验仅在研究数 >= 10 时有意义 (metabias 的 k.min 默认 10)。",
  "  4. Egger 回归对 SMD 有偏倚, 严谨结论建议 BIAS_METHOD = \"Pustejovsky\" 重跑。",
  "  5. 研究单位是区域类型而非独立文献, 效应量只解释为区域层面关联, 不作因果推断。",
  "  6. 若实际研究设计不是按 CPDOE 分组、或结局变量不是 As, 请修改配置区后重跑。"
), file.path(OUT_DIR, "00_运行摘要.txt"))

cat("\n完成, 结果输出至:", OUT_DIR, "\n")
