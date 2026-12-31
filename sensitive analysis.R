
rm(list=ls())
setwd("E:/phD/分析模块/16s_sci_3/Meta分析/")

if (!requireNamespace("meta", quietly = TRUE)) install.packages("meta")
library(meta)



## --------- 0. Configuration Area----------
DATA_FILE     <- "data2all.csv"
FILE_ENC      <- "GB18030"
STUDY_VAR     <- "Regional types"   
GROUP_VAR     <- "CPDOE"           
GROUP_CUT     <- 0                 
OUTCOME_VAR   <- "As"             
LOG_OUTCOME   <- TRUE             
BIAS_METHOD   <- "Egger"        
EXCLUDE_STUDY <- NULL          
OUT_DIR       <- getwd()


## ---------- 1.  ----------
clean_num <- function(v) {
  v <- trimws(as.character(v))
  v[is.na(v)] <- ""            # NA clean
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
cat("read:", nrow(md), "row,", ncol(md), "column\n")

need <- unique(c(STUDY_VAR, GROUP_VAR, OUTCOME_VAR))
if (!all(need %in% names(md)))
  stop("Missing columns: ", paste(setdiff(need, names(md)), collapse = ", "))

dat <- data.frame(
  studlab = trimws(as.character(md[[STUDY_VAR]])),
  grp     = clean_num(md[[GROUP_VAR]]),
  y       = clean_num(md[[OUTCOME_VAR]]),
  stringsAsFactors = FALSE
)
if (LOG_OUTCOME) dat$y <- log1p(dat$y)
dat <- dat[!is.na(dat$studlab) & !is.na(dat$grp) & !is.na(dat$y), ]
cat("Effective observation:", nrow(dat), " Research number:", length(unique(dat$studlab)), "\n")

## ---------- 2. ----------
# e = GROUP_VAR > GROUP_CUT；c = 其余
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
cat("Number of studies eligible for meta-analysis:", nrow(agg), "\n")
if (nrow(agg) < 3) stop("Insufficient number of valid studies, so sensitivity analysis cannot be performed")
write.csv(agg, file.path(OUT_DIR, "Sens_study_level.csv"), row.names = FALSE)

## ---------- 3. main model ----------
mod <- metacont(n.e, mean.e, sd.e, n.c, mean.c, sd.c,
                sm = "SMD", studlab = studlab, data = agg)
summary(mod)
writeLines(capture.output(summary(mod)),
           file.path(OUT_DIR, "Sens_main_summary.txt"))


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

## ---------- 4.Funnel plot and Egger’s test ----------
pdf(file.path(OUT_DIR, "Fig_funnel.pdf"), width = 7, height = 6)
funnel(mod)
dev.off()
eg <- tryCatch(metabias(mod, method.bias = BIAS_METHOD),
               error = function(e) NULL)

egger_p <- if (is.null(eg) || is.null(eg$pval)) NA_real_ else as.numeric(eg$pval)
cat(BIAS_METHOD, " p =", egger_p, "\n")

pdf(file.path(OUT_DIR, "Fig_forest_main.pdf"), width = 9, height = 8)
forest(mod)
dev.off()

## ---------- 5. Sensitivity analysis of the leave-one-out method ----------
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
cat("Leave-one-out method combined effect range:", paste(round(range(inf_tab$TE), 4), collapse = " ~ "), "\n")

## ---------- 6.  ----------
if (is.null(EXCLUDE_STUDY)) {
  ex_id <- which.max(agg$n.e + agg$n.c)
  EXCLUDE_STUDY <- as.character(agg$studlab[ex_id])
} else {
  ex_id <- which(as.character(agg$studlab) == EXCLUDE_STUDY)
  if (length(ex_id) == 0) stop("Unable to find the studies to be excluded: ", EXCLUDE_STUDY)
}
mod2 <- metacont(n.e, mean.e, sd.e, n.c, mean.c, sd.c,
                 sm = "SMD", studlab = studlab, data = agg,
                 exclude = ex_id)
summary(mod2)
writeLines(capture.output(summary(mod2)),
           file.path(OUT_DIR, "Sens_exclude_study.txt"))
cat("Excluded from the study:", EXCLUDE_STUDY, "\n")

## ---------- 7. ----------
writeLines(c(
  "=== Summary of Sensitivity Analysis Run ===",
  sprintf("data origin: %s (coding %s), original %d row", DATA_FILE, FILE_ENC, nrow(md)),
  sprintf("Valid observations: %d lines; Eligible for inclusion in the study: %d", nrow(dat), nrow(agg)),
  sprintf("Research institution: %s; Grouping: %s > %s is the experimental group, and the rest are the control group",
          STUDY_VAR, GROUP_VAR, GROUP_CUT),
  sprintf("Outcome variable: %s (log1p = %s); effect size: SMD (Hedges g)",
          OUTCOME_VAR, LOG_OUTCOME),
  sprintf("%s  p = %.6g", BIAS_METHOD, egger_p),
  sprintf("Leave-one-out method combined effect range: %.4f ~ %.4f",
          min(inf_tab$TE), max(inf_tab$TE)),
  sprintf("Excluded from the study: %s (largest sample size)", EXCLUDE_STUDY),
  "",
  "输出文件:",
  "  Sens_main_summary.txt / Sens_exclude_study.txt",
  "  Sens_study_level.csv",
  "  Sens_leave_one_out.csv",
  "  Sens_model_comparison.csv",
  "  Fig_funnel.pdf / Fig_forest_main.pdf / Fig_forest_leave_one_out.pdf",
  "","Methodological note:",
"  1. The original code treats the 6 metal concentration columns as the 6 statistical parameter values of metacont, which is methodologically invalid;" ,
"     metacont requires the n/mean/sd for both the experimental and control groups; this script reconstructs them based on the assumptions in the configuration section." ,
" 2. Sensitivity analysis primarily used the metainf() leave-one-out method, supplemented by comparisons between fixed/random models and the exclusion of specific studies." ,
" 3. The funnel plot asymmetry test is meaningful only when the number of studies >= 10 (the default k.min for metabias is 10)." ,
" 4. Egger regression indicates bias in SMD; to reach a rigorous conclusion, it is recommended to rerun with BIAS_METHOD = \"Pustejovsky\"." ,
" 5. The research units are regions rather than independent documents; effect sizes are interpreted only as associations at the regional level, and no causal inferences are made." ,
" 6. If the actual study design is not grouped by CPDOE, or the outcome variable is not As, please modify the configuration section and rerun."
), file.path(OUT_DIR, "00_运行摘要.txt"))

cat("\nCompleted, results output to:", OUT_DIR, "\n")
