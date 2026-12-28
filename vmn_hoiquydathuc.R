# Mô tả CRP theo từng nhóm loaivmn
m %>%
  group_by(loaivmn) %>%
  summarise(
    n = sum(!is.na(crp)),
    median = median(crp, na.rm = TRUE),
    Q1 = quantile(crp, 0.25, na.rm = TRUE),
    Q3 = quantile(crp, 0.75, na.rm = TRUE)
  )

# Kiểm định Kruskal-Wallis
kruskal.test(crp ~ loaivmn, data = m)

# từng cặp
pairwise.wilcox.test(
  m$crp,
  m$loaivmn,
  p.adjust.method = "BH",
  exact = FALSE
)
# TẠO BIẾN 
m <- m %>%
  mutate(
    crptang = factor(
      ifelse(is.na(crp), NA, ifelse(crp > 40, 1, 0)),
      levels = c(0, 1)
    ),
    
    crpele = factor(
      case_when(
        is.na(crp) ~ NA_real_,
        crp < 40 ~ 1,
        crp <= 100 ~ 2,
        crp > 100 ~ 3
      ),
      levels = c(1, 2, 3)
    )
  )
# so sánh crptang
tab_crptang <- table(m$crptang, m$loaivmn)

tab_crptang

chisq.test(tab_crptang)$expected

# Kiểm định
if (any(chisq.test(tab_crptang)$expected < 5)) {
  fisher.test(tab_crptang)
} else {
  chisq.test(tab_crptang)
}

# CRP 3 mức
tab_crpele <- table(m$crpele, m$loaivmn)

tab_crpele

chisq.test(tab_crpele)$expected

# Kiểm định
if (any(chisq.test(tab_crpele)$expected < 5)) {
  fisher.test(tab_crpele)
} else {
  chisq.test(tab_crpele)
}

# ĐƠN BIẾN ĐA THỨC
library(mice)
library(dplyr)

# 1. Khai báo biến đưa vào MICE
mi_vars2 <- c(
  "loaivmn",
  "tuoi", "gioitinh",
  "daudau", "bssot", "nonoi", "dtd",
  "gcsgiam", "daumangnao", "dautkdinhvi",
  "wbc", "crp", "pct", "na", "cl",
  "egfr"
)

# 2. Chuẩn bị dữ liệu
data_mi2 <- m[, mi_vars2, drop = FALSE]

# Đảm bảo kết cục là biến phân loại
data_mi2$loaivmn <- factor(data_mi2$loaivmn)

# 3. Khởi tạo MICE
ini2 <- mice(data_mi2, maxit = 0, printFlag = FALSE)

# 4. Chỉ nội suy CRP và PCT
meth2 <- ini2$method
meth2[] <- ""
meth2["crp"] <- "pmm"
meth2["pct"] <- "pmm"

# 5. Predictor Matrix
pred2 <- ini2$predictorMatrix
pred2[,] <- 0

pred2["crp", ] <- 1
pred2["pct", ] <- 1

diag(pred2) <- 0

# 6. Chạy MICE
set.seed(123)

imp_final2 <- mice(
  data_mi2,
  m = 30,
  maxit = 20,
  method = meth2,
  predictorMatrix = pred2,
  printFlag = TRUE
)
# Phân bố kết cục
table(m$loaivmn, useNA = "ifany")

# Kiểm tra nội suy
imp_final2

# Kiểm tra số lượng CRP và PCT còn thiếu
colSums(is.na(complete(imp_final2, 1)))

# tạo crptang trong imp_final2
data_list2 <- lapply(1:imp_final2$m, function(i) {
dat <- complete(imp_final2, action = i)
dat$crptang <- factor(
  ifelse(dat$crp > 40, 1, 0),
  levels = c(0, 1)
)
dat
})

# CODE ĐƠN BIẾN

library(mice)
library(nnet)
library(dplyr)

# Danh sách biến độc lập từ code cũ + crptang
u_vars <- c(
  "gioitinh", "bmi", "tuoi",
  "daudau", "bssot", "nhinmo", "soanhsang",
  "giamthinhluc", "nonoi", "bsrlyt", "cogiat",
  "dtd", "cushing", "stroke", "tcvmn", "xoang",
  "ptsonao", "hiv", "ungthu", "daumangnao",
  "dautkdinhvi", "caubangquang", "tst",
  "hatt", "hatr", "rr", "tem", "gcs",
  "wbc", "neu", "lym", "eos", "hb", "plt",
  "egfr", "ast", "alt", "na", "ka", "cl",
  "crp", "pct", "crptang",
  "naseg", "clseg", "gcsgiam"
)

# Chỉ giữ các biến thực sự có trong dữ liệu
u_vars <- intersect(u_vars, names(m))

# Tạo 30 bộ dữ liệu hoàn chỉnh
data_list2 <- lapply(1:imp_final2$m, function(i) {
  
  dat <- m
  dat_imp <- complete(imp_final2, action = i)
  
  dat$crp <- dat_imp$crp
  dat$pct <- dat_imp$pct
  
  dat$crptang <- factor(
    ifelse(dat$crp > 40, 1, 0),
    levels = c(0, 1)
  )
  
  dat$loaivmn <- factor(
    dat$loaivmn,
    levels = c(0, 1, 2)
  )
  
  dat
})

library(nnet)
library(mice)

# 1. Hàm hồi quy đơn biến (đã thêm Wald chi-square)
run_multi_uni <- function(var) {
  
  fits <- lapply(data_list2, function(dat) {
    formula_uni <- reformulate(var, response = "loaivmn")
    tryCatch(
      multinom(formula_uni, data = dat, trace = FALSE, maxit = 500, Hess = TRUE),
      error = function(e) NULL
    )
  })
  
  if (any(sapply(fits, is.null))) return(NULL)
  
  coef_list <- lapply(fits, function(fit) {
    b <- coef(fit)
    b_vec <- as.vector(t(b))
    names(b_vec) <- as.vector(t(outer(rownames(b), colnames(b), paste, sep = ":")))
    v <- diag(vcov(fit))
    common <- intersect(names(b_vec), names(v))
    list(Q = b_vec[common], U = v[common])
  })
  
  common_terms <- Reduce(intersect, lapply(coef_list, function(x) names(x$Q)))
  if (length(common_terms) == 0) return(NULL)
  
  result <- lapply(common_terms, function(term) {
    Q <- sapply(coef_list, function(x) x$Q[term])
    U <- sapply(coef_list, function(x) x$U[term])
    
    pooled <- pool.scalar(Q = Q, U = U, n = min(sapply(fits, nobs)), k = 1)
    se <- sqrt(pooled$t)
    z_val <- pooled$qbar / se
    
    data.frame(
      Bien = var,
      SoSanh = sub(":.*", "", term),
      HeSo = sub("^[^:]*:", "", term),
      Beta = pooled$qbar,
      SE = se,
      Wald = z_val^2,   # <-- Thêm Wald chi bình phương
      OR = exp(pooled$qbar),
      KTC95_duoi = exp(pooled$qbar - qt(0.975, pooled$df) * se),
      KTC95_tren = exp(pooled$qbar + qt(0.975, pooled$df) * se),
      P_value = 2 * pt(abs(z_val), df = pooled$df, lower.tail = FALSE)
    )
  })
  
  bind_rows(result)
}

# 2. Chạy hồi quy
result_uni_raw <- bind_rows(lapply(u_vars, run_multi_uni))

# 3. Định dạng và xoay bảng sang dạng ngang (1 vs 0 và 2 vs 0)
result_uni_wide <- result_uni_raw %>%
  filter(HeSo != "(Intercept)") %>%
  mutate(
    Beta = sprintf("%.3f", Beta),
    SE = sprintf("%.3f", SE),
    Wald = sprintf("%.3f", Wald),
    OR_95CI = sprintf("%.3f (%.3f - %.3f)", OR, KTC95_duoi, KTC95_tren),
    P = ifelse(P_value < 0.001, "<0.001", sprintf("%.3f", P_value))
  ) %>%
  select(Bien, HeSo, SoSanh, Beta, SE, Wald, OR_95CI, P) %>%
  pivot_wider(
    names_from = SoSanh,
    values_from = c(Beta, SE, Wald, OR_95CI, P),
    names_glue = "{.value}_{SoSanh}"
  ) %>%
  # Sắp xếp đúng thứ tự cột: nhóm 1 vs 0 trước, nhóm 2 vs 0 sau
  select(
    Bien, HeSo,
    Beta_1, SE_1, Wald_1, OR_95CI_1, P_1,
    Beta_2, SE_2, Wald_2, OR_95CI_2, P_2
  )

# Xem trước bảng trong R
View(as.data.frame(result_uni_wide))

library(openxlsx)

# 1. Tạo workbook và sheet
wb <- createWorkbook()
addWorksheet(wb, "Don bien da thuc")

# 2. Tạo style định dạng
style_header_top <- createStyle(
  fontSize = 11, textDecoration = "bold",
  halign = "center", valign = "center",
  fgFill = "#D9E1F2",
  border = "TopBottomLeftRight", borderStyle = "thin"
)

style_header_sub <- createStyle(
  fontSize = 10, textDecoration = "bold",
  halign = "center", valign = "center",
  fgFill = "#EDF2F8",
  border = "TopBottomLeftRight", borderStyle = "thin"
)

style_text <- createStyle(
  halign = "left", valign = "center",
  border = "TopBottomLeftRight", borderStyle = "thin"
)

style_num <- createStyle(
  halign = "center", valign = "center",
  border = "TopBottomLeftRight", borderStyle = "thin"
)

# 3. Ghi tiêu đề dòng 1 và gộp ô (merge)
writeData(wb, 1, "Biến", startCol = 1, startRow = 1)
writeData(wb, 1, "Hệ số", startCol = 2, startRow = 1)
writeData(wb, 1, "So sánh nhóm 1 vs 0", startCol = 3, startRow = 1)
writeData(wb, 1, "So sánh nhóm 2 vs 0", startCol = 8, startRow = 1)

mergeCells(wb, 1, cols = 1, rows = 1:2)   # Gộp ô "Biến"
mergeCells(wb, 1, cols = 2, rows = 1:2)   # Gộp ô "Hệ số"
mergeCells(wb, 1, cols = 3:7, rows = 1)   # Gộp 5 cột nhóm 1 vs 0
mergeCells(wb, 1, cols = 8:12, rows = 1)  # Gộp 5 cột nhóm 2 vs 0

# 4. Ghi tiêu đề dòng 2
sub_headers <- c(
  "Beta", "SE", "Wald χ²", "OR (95% CI)", "p",
  "Beta", "SE", "Wald χ²", "OR (95% CI)", "p"
)
writeData(wb, 1, t(sub_headers), startCol = 3, startRow = 2, colNames = FALSE)

# 5. Ghi dữ liệu từ dòng 3 (không ghi lại tên cột cũ)
writeData(wb, 1, as.data.frame(result_uni_wide), startCol = 1, startRow = 3, colNames = FALSE)

# 6. Áp dụng style cho toàn bộ bảng
n_rows <- nrow(result_uni_wide) + 2

addStyle(wb, 1, style_header_top, rows = 1, cols = 1:12, gridExpand = TRUE)
addStyle(wb, 1, style_header_top, rows = 2, cols = 1:2, gridExpand = TRUE)
addStyle(wb, 1, style_header_sub, rows = 2, cols = 3:12, gridExpand = TRUE)

addStyle(wb, 1, style_text, rows = 3:n_rows, cols = 1:2, gridExpand = TRUE)
addStyle(wb, 1, style_num, rows = 3:n_rows, cols = 3:12, gridExpand = TRUE)

# 7. Tự động chỉnh độ rộng cột cho dễ nhìn
setColWidths(wb, 1, cols = 1:12, widths = c(14, 14, 10, 9, 10, 22, 9, 10, 9, 10, 22, 9))

# 8. Lưu file Excel
saveWorkbook(wb, file = "dathucdonbien_2.xlsx", overwrite = TRUE)

cat("Đã xuất thành công file: dathucdonbien_2.xlsx tại thư mục:", getwd(), "\n")

# ĐA CỘNG TUYẾN VÀ TƯƠNG QUAN
library(dplyr)
library(car)

# 1. Danh sách biến đưa vào phân tích
vars_cor_vif <- c(
  "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
  "daumangnao", "dautkdinhvi",
  "wbc", "crp", "pct",
  "naseg", "clseg"
)

# Kiểm tra biến có đầy đủ trong dữ liệu
setdiff(vars_cor_vif, names(data_list2[[1]]))


# ==========================================
# 2. KIỂM TRA TƯƠNG QUAN SPEARMAN
# ==========================================

# Chuyển các biến về dạng số
chuyen_so <- function(dat, vars) {
  x <- dat[, vars, drop = FALSE]
  
  x[] <- lapply(x, function(z) {
    as.numeric(as.character(z))
  })
  
  x
}

# Tính tương quan trên 30 bộ dữ liệu
cor_list <- lapply(data_list2, function(dat) {
  x <- chuyen_so(dat, vars_cor_vif)
  
  cor(
    x,
    method = "spearman",
    use = "pairwise.complete.obs"
  )
})

# Lấy ma trận tương quan trung vị
cor_median <- apply(
  simplify2array(cor_list),
  c(1, 2),
  median,
  na.rm = TRUE
)

# Ma trận tương quan
round(cor_median, 3)


# Chuyển ma trận thành bảng các cặp biến
sap_xep_cor <- function(mat) {
  
  idx <- which(upper.tri(mat), arr.ind = TRUE)
  
  data.frame(
    bien_1 = rownames(mat)[idx[, 1]],
    bien_2 = colnames(mat)[idx[, 2]],
    rho = mat[idx]
  ) %>%
    mutate(
      abs_rho = abs(rho),
      muc_tuong_quan = case_when(
        abs_rho < 0.3 ~ "Yếu",
        abs_rho < 0.7 ~ "Vừa",
        TRUE ~ "Mạnh"
      ),
      rho = round(rho, 3),
      abs_rho = round(abs_rho, 3)
    ) %>%
    arrange(desc(abs_rho)) %>%
    select(bien_1, bien_2, rho, abs_rho, muc_tuong_quan)
}

cor_sorted <- sap_xep_cor(cor_median)

# Xem bảng tương quan
cor_sorted


# ==========================================
# 3. KIỂM TRA ĐA CỘNG TUYẾN VIF/GVIF
# ==========================================

# Các biến phân loại
factor_vars <- c(
  "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
  "daumangnao", "dautkdinhvi", "naseg", "clseg"
)

# Hàm tính VIF/GVIF trên từng bộ dữ liệu
tinh_vif <- function(dat, lan) {
  
  dat[factor_vars] <- lapply(
    dat[factor_vars],
    function(x) factor(as.character(x))
  )
  
  fit <- glm(
    reformulate(vars_cor_vif, response = "kqvmn"),
    data = dat,
    family = binomial
  )
  
  v <- car::vif(fit)
  
  if (is.matrix(v)) {
    
    result <- data.frame(
      variable = rownames(v),
      GVIF = v[, "GVIF"],
      Df = v[, "Df"],
      GVIF_adjusted = v[, "GVIF^(1/(2*Df))"]
    )
    
  } else {
    
    result <- data.frame(
      variable = names(v),
      GVIF = as.numeric(v),
      Df = 1,
      GVIF_adjusted = sqrt(as.numeric(v))
    )
  }
  
  result$imputation <- lan
  result
}

# Tính VIF trên 30 bộ dữ liệu
vif_all <- bind_rows(lapply(1:30, function(i) {
  tinh_vif(data_list2[[i]], i)
}))

# Tổng hợp kết quả
vif_summary <- vif_all %>%
  group_by(variable) %>%
  summarise(
    GVIF_median = median(GVIF, na.rm = TRUE),
    GVIF_max = max(GVIF, na.rm = TRUE),
    GVIF_adjusted_median = median(GVIF_adjusted, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(GVIF_adjusted_median), desc(GVIF_median))

# Xem kết quả
vif_summary

# BMA
# ==========================================
# PHẦN 4: BMA (ĐÃ SỬA LỖI TÊN BIẾN data_list2)
# ==========================================
library(mlogitBMA)

outcome_bma <- "loaivmn"

bma_vars_both <- c(
  "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
  "daumangnao", "dautkdinhvi",
  "wbc", "crp", "pct",
  "naseg", "clseg"
)

factor_vars <- c(
  "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
  "daumangnao", "dautkdinhvi",
  "naseg", "clseg"
)

# Sửa data_bma[[1]] thành data_list2[[1]]
factor_levels <- lapply(factor_vars, function(v) {
  x <- data_list2[[1]][[v]]
  if (is.factor(x)) {
    levels(x)
  } else {
    sort(unique(as.character(x[!is.na(x)])))
  }
})
names(factor_levels) <- factor_vars

tao_bma_data <- function(dat) {
  dat <- dat[, c(outcome_bma, bma_vars_both), drop = FALSE]
  dat$loaivmn <- factor(as.character(dat$loaivmn), levels = c("0", "1", "2"))
  
  for (v in factor_vars) {
    dat[[v]] <- factor(as.character(dat[[v]]), levels = factor_levels[[v]])
  }
  
  x <- dat[, bma_vars_both, drop = FALSE]
  mm <- model.matrix(~ ., data = x)
  mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  
  data.frame(loaivmn = dat$loaivmn, mm, check.names = TRUE)
}

data_bma_numeric <- lapply(data_list2, tao_bma_data)

formula_bma <- reformulate(
  setdiff(names(data_bma_numeric[[1]]), "loaivmn"),
  response = "loaivmn"
)

set.seed(123)
bma_loaivmn_results <- lapply(data_bma_numeric, function(dat) {
  mlogitBMA::bic.mlogit(
    f = formula_bma,
    data = dat,
    base.choice = 1,
    approx = TRUE,
    include.intercepts = TRUE,
    verbose = FALSE
  )
})

pip_list <- lapply(bma_loaivmn_results, function(x) {
  pip <- x$bic.glm$probne0
  names(pip) <- x$bic.glm$namesx
  pip
})

pip_mean <- rowMeans(do.call(cbind, pip_list), na.rm = TRUE)

bma_pip_table <- data.frame(
  Bien = names(pip_mean),
  PIP = as.numeric(pip_mean)
) %>%
  filter(Bien != "Intercept.1") %>%
  arrange(desc(PIP))

print(bma_pip_table, row.names = FALSE)


# ==========================================
# PHẦN 5: ĐA THỨC ĐA BIẾN & GỘP RUBIN CHUẨN (KHÔNG LỆCH HÀNG)
# ==========================================
library(mice)
library(nnet)
library(broom)
library(dplyr)

# Tạo imp_list đồng nhất: clseg (1 = 96-106 đối chiếu, 2 = <96, 3 = >106) và crp_10 (mỗi 10 mg/L)
imp_list <- mice::complete(imp_final2, action = "all")

imp_list <- lapply(imp_list, function(d) {
  d %>%
    mutate(
      clseg = case_when(
        cl >= 96 & cl <= 106 ~ "1",
        cl < 96              ~ "2",
        cl > 106             ~ "3",
        TRUE                 ~ NA_character_
      ),
      clseg   = factor(clseg, levels = c("1", "2", "3")),
      loaivmn = relevel(factor(loaivmn), ref = "0"),
      crp_10  = crp / 10
    )
})

# Chạy mô hình multinom trên 30 bộ dữ liệu
fit_multi <- lapply(imp_list, function(d) {
  nnet::multinom(
    loaivmn ~ daudau + bssot + crp_10 + clseg + daumangnao + dautkdinhvi,
    data = d,
    maxit = 500,
    trace = FALSE,
    Hess = TRUE
  )
})

# Dùng trực tiếp mice::pool() -> tự động khớp đúng y.level và term, tuyệt đối không lệch hàng
sum_pool <- as.data.frame(summary(pooled_obj, conf.int = FALSE))

pooled_multi <- sum_pool %>%
  mutate(
    Outcome = if ("y.level" %in% names(.)) {
      as.character(y.level)
    } else if ("response" %in% names(.)) {
      as.character(response)
    } else {
      sub(":.*", "", as.character(term))
    },
    Bien = if ("y.level" %in% names(.) || "response" %in% names(.)) {
      as.character(term)
    } else {
      sub("^[^:]*:", "", as.character(term))
    },
    crit     = qt(0.975, df = df),
    lower_OR = exp(estimate - crit * std.error),
    upper_OR = exp(estimate + crit * std.error)
  ) %>%
  transmute(
    Outcome,
    Bien,
    Beta     = round(estimate, 3),
    SE       = round(std.error, 3),
    OR       = round(exp(estimate), 3),
    lower_OR = round(lower_OR, 3),
    upper_OR = round(upper_OR, 3),
    p        = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value)),
    df       = round(df, 1)
  )
pooled_multi$Outcome <- rep(c("1", "2"), each = nrow(pooled_multi) / 2)
print(pooled_multi, row.names = FALSE)

# ==========================================
# 1. HEURISTIC SHRINKAGE FACTOR (Gộp trung vị qua 30 bộ dữ liệu)
# ==========================================
shrink_vec <- sapply(imp_list, function(d) {
  fit_full <- multinom(
    loaivmn ~ daudau + bssot + crp + clseg + daumangnao + dautkdinhvi,
    data = d, maxit = 500, trace = FALSE
  )
  fit_null <- multinom(loaivmn ~ 1, data = d, maxit = 500, trace = FALSE)
  
  lr_chisq <- 2 * (as.numeric(logLik(fit_full)) - as.numeric(logLik(fit_null)))
  df_model <- length(coef(fit_full)) - 2
  (lr_chisq - df_model) / lr_chisq
})

cat("Heuristic Shrinkage - Trung vị (Min - Max) qua 30 tập:",
    sprintf("%.3f (%.3f - %.3f)\n",
            median(shrink_vec), min(shrink_vec), max(shrink_vec)))

# ==========================================
# B. KIỂM ĐỊNH NỘI TẠI BOOTSTRAP (Thay thế rms::lrm bằng multinom + crp_10)
# ------------------------------------------------------------------------------
tinh_chi_so <- function(y_bin, pred) {
  p <- pmin(pmax(pred, 1e-6), 1 - 1e-6)
  lp <- qlogis(p)
  
  auc_val <- as.numeric(auc(roc(y_bin, p, quiet = TRUE)))
  brier   <- mean((y_bin - p)^2)
  slope   <- unname(coef(glm(y_bin ~ lp, family = binomial))[2])
  
  c(AUC = auc_val, Brier = brier, Slope = slope)
}

chay_boot_multinom_1tap <- function(d, B_iter = 200) {
  n <- nrow(d)
  f_multi <- loaivmn ~ daudau + bssot + crp_10 + clseg + daumangnao + dautkdinhvi
  
  # 1. Mô hình gốc trên toàn bộ tập d
  fit_orig <- multinom(f_multi, data = d, maxit = 500, trace = FALSE)
  pm_orig  <- predict(fit_orig, newdata = d, type = "probs")
  
  lay_cap <- function(pm, y_vec, target) {
    idx <- as.character(y_vec) %in% c("0", target)
    y_bin <- ifelse(as.character(y_vec[idx]) == target, 1, 0)
    pred  <- pm[idx, target] / (pm[idx, "0"] + pm[idx, target])
    list(y = y_bin, p = pred)
  }
  
  c1_orig <- lay_cap(pm_orig, d$loaivmn, "1")
  c2_orig <- lay_cap(pm_orig, d$loaivmn, "2")
  
  res1_orig <- tinh_chi_so(c1_orig$y, c1_orig$p)
  res2_orig <- tinh_chi_so(c2_orig$y, c2_orig$p)
  
  # 2. Vòng lặp Bootstrap
  opt1 <- opt2 <- matrix(NA, nrow = B_iter, ncol = 3, dimnames = list(NULL, c("AUC", "Brier", "Slope")))
  
  for (b in seq_len(B_iter)) {
    idx_b <- sample(seq_len(n), size = n, replace = TRUE)
    d_b   <- d[idx_b, ]
    
    fit_b <- tryCatch(
      multinom(f_multi, data = d_b, maxit = 500, trace = FALSE),
      error = function(e) NULL
    )
    if (is.null(fit_b)) next
    
    pm_train <- predict(fit_b, newdata = d_b, type = "probs")
    pm_test  <- predict(fit_b, newdata = d,   type = "probs")
    
    tr1 <- lay_cap(pm_train, d_b$loaivmn, "1")
    te1 <- lay_cap(pm_test,  d$loaivmn,   "1")
    opt1[b, ] <- tinh_chi_so(tr1$y, tr1$p) - tinh_chi_so(te1$y, te1$p)
    
    tr2 <- lay_cap(pm_train, d_b$loaivmn, "2")
    te2 <- lay_cap(pm_test,  d$loaivmn,   "2")
    opt2[b, ] <- tinh_chi_so(tr2$y, tr2$p) - tinh_chi_so(te2$y, te2$p)
  }
  
  opt1_mean <- colMeans(opt1, na.rm = TRUE)
  opt2_mean <- colMeans(opt2, na.rm = TRUE)
  
  data.frame(
    Nhanh             = c("Nhóm 1 vs. Nhóm 0", "Nhóm 2 vs. Nhóm 0"),
    AUC_bieu_kien     = c(res1_orig["AUC"], res2_orig["AUC"]),
    AUC_hieu_chinh    = c(res1_orig["AUC"] - opt1_mean["AUC"], res2_orig["AUC"] - opt2_mean["AUC"]),
    Optimism_AUC      = c(opt1_mean["AUC"], opt2_mean["AUC"]),
    Calibration_Slope = c(1 - opt1_mean["Slope"], 1 - opt2_mean["Slope"]),
    Brier_hieu_chinh  = c(res1_orig["Brier"] - opt1_mean["Brier"], res2_orig["Brier"] - opt2_mean["Brier"])
  )
}

set.seed(2026)
boot_30_all <- bind_rows(lapply(imp_list, chay_boot_multinom_1tap, B_iter = 200))

bang_overfitting_pooled <- boot_30_all %>%
  group_by(Nhanh) %>%
  summarise(
    AUC_bieu_kien     = sprintf("%.3f", mean(AUC_bieu_kien)),
    AUC_hieu_chinh    = sprintf("%.3f (%.3f–%.3f)", mean(AUC_hieu_chinh), min(AUC_hieu_chinh), max(AUC_hieu_chinh)),
    Optimism_AUC      = sprintf("%.3f", mean(Optimism_AUC)),
    Calibration_Slope = sprintf("%.3f (%.3f–%.3f)", mean(Calibration_Slope), min(Calibration_Slope), max(Calibration_Slope)),
    Brier_hieu_chinh  = sprintf("%.3f", mean(Brier_hieu_chinh)),
    .groups = "drop"
  )

cat("\n--- BẢNG KIỂM ĐỊNH NỘI TẠI BOOTSTRAP ---\n")
print(as.data.frame(bang_overfitting_pooled), row.names = FALSE)