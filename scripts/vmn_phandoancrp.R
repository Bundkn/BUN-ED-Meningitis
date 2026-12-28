library(mice)
library(dplyr)
library(car)
library(BMA)

# Chuyển 30 bộ dữ liệu thành dạng long
imp_long <- complete(imp_final, action = "long", include = TRUE)

# Tạo hai biến phân nhóm CRP
imp_long <- imp_long %>%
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

# Chuyển lại thành đối tượng mids
imp_final2 <- as.mids(imp_long)

# Kiểm tra số bộ dữ liệu
imp_final2$m

# Kiểm tra phân bố CRP ở bộ dữ liệu thứ nhất
d1 <- complete(imp_final2, 1)

table(d1$crptang)
table(d1$crpele)

summary(d1$crp)

# ĐƠN BIẾN 2 mức
fit_crptang <- with(
  imp_final2,
  glm(kqvmn ~ crptang,
      family = binomial)
)

# Pool kết quả
pooled_crptang <- pool(fit_crptang)

# Lấy kết quả
tab <- summary(pooled_crptang)

# Tính OR và KTC 95%
result_crptang <- tab %>%
  mutate(
    OR = exp(estimate),
    Lower95 = exp(estimate - qt(0.975, df) * std.error),
    Upper95 = exp(estimate + qt(0.975, df) * std.error),
    `OR (95% CI)` = sprintf(
      "%.3f (%.3f–%.3f)",
      OR, Lower95, Upper95
    ),
    p_value = ifelse(
      p.value < 0.001,
      "<0.001",
      sprintf("%.3f", p.value)
    )
  ) %>%
  select(
    term,
    OR,
    Lower95,
    Upper95,
    `OR (95% CI)`,
    p_value
  )

# Hiển thị
print(result_crptang)

# Bảng chỉ giữ biến CRP
result_crptang_table <- result_crptang %>%
  filter(term != "(Intercept)") %>%
  mutate(
    Bien = "CRP >40 so với CRP ≤40"
  ) %>%
  select(Bien, `OR (95% CI)`, p_value)

print(result_crptang_table)

# ĐƠN BIẾN 3 mức
fit_crpele <- with(
  imp_final2,
  glm(kqvmn ~ crpele,
      family = binomial)
)
# Pool kết quả
pooled_crpele <- pool(fit_crpele)

# Lấy kết quả
tab <- summary(pooled_crpele)

# Tính OR và KTC 95%
result_crpele <- tab %>%
  mutate(
    OR = exp(estimate),
    Lower95 = exp(estimate - qt(0.975, df) * std.error),
    Upper95 = exp(estimate + qt(0.975, df) * std.error),
    `OR (95% CI)` = sprintf(
      "%.3f (%.3f–%.3f)",
      OR, Lower95, Upper95
    ),
    p_value = ifelse(
      p.value < 0.001,
      "<0.001",
      sprintf("%.3f", p.value)
    )
  ) %>%
  select(
    term,
    OR,
    Lower95,
    Upper95,
    `OR (95% CI)`,
    p_value
  )

# Hiển thị
print(result_crpele)

# ĐA BIẾN
# =========================================================
# 1. THƯ VIỆN
# =========================================================

library(mice)
library(dplyr)
library(car)
library(BMA)

# =========================================================
# 2. KHAI BÁO BIẾN
# =========================================================

# Mô hình 3: CRP nhị phân
vars3 <- c(
  "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
  "daumangnao", "dautkdinhvi",
  "wbc", "crptang", "pct",
  "naseg", "clseg"
)

# Mô hình 4: CRP ba mức
vars4 <- c(
  "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
  "daumangnao", "dautkdinhvi",
  "wbc", "crpele", "pct",
  "naseg", "clseg"
)

# =========================================================
# 3. TẠO 30 BỘ DỮ LIỆU
# =========================================================

tao_data_mi <- function(i) {
  
  dat <- complete(imp_final2, action = i)
  
  # Bổ sung biến phân nhóm Na và Cl từ dữ liệu gốc
  dat$naseg <- m$naseg
  dat$clseg <- m$clseg
  
  dat
}

data_list <- lapply(1:30, tao_data_mi)

# Kiểm tra
length(data_list)
# TƯƠNG QUAN
# =========================================================
# 4. HÀM CHUYỂN BIẾN VỀ DẠNG SỐ
# =========================================================

chuyen_so <- function(dat, vars) {
  
  x <- dat[, vars, drop = FALSE]
  
  x[] <- lapply(x, function(z) {
    as.numeric(as.character(z))
  })
  
  x
}

# =========================================================
# 5. TÍNH TƯƠNG QUAN
# =========================================================

# Mô hình CRPtang
cor3 <- lapply(data_list, function(dat) {
  x <- chuyen_so(dat, vars3)
  cor(x, method = "spearman",
      use = "pairwise.complete.obs")
})

# Mô hình CRPele
cor4 <- lapply(data_list, function(dat) {
  x <- chuyen_so(dat, vars4)
  cor(x, method = "spearman",
      use = "pairwise.complete.obs")
})

# Trung vị 30 ma trận
cor3_median <- apply(
  simplify2array(cor3),
  c(1, 2), median, na.rm = TRUE
)

cor4_median <- apply(
  simplify2array(cor4),
  c(1, 2), median, na.rm = TRUE
)

# Xem ma trận
round(cor3_median, 3)
round(cor4_median, 3)

# =========================================================
# 6. SẮP XẾP CÁC CẶP TƯƠNG QUAN
# =========================================================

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
      rho = round(rho, 3)
    ) %>%
    arrange(desc(abs_rho)) %>%
    select(bien_1, bien_2, rho, abs_rho, muc_tuong_quan)
}

cor3_sorted <- sap_xep_cor(cor3_median)
cor4_sorted <- sap_xep_cor(cor4_median)

# Xem kết quả
cor3_sorted
cor4_sorted
# =========================================================
# 7. HÀM TÍNH VIF/GVIF
# =========================================================

tinh_vif <- function(dat, vars, lan) {
  
  fit <- glm(
    reformulate(vars, response = "kqvmn"),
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

# =========================================================
# 8. TÍNH VIF CHO 30 BỘ DỮ LIỆU
# =========================================================

vif3 <- bind_rows(lapply(1:30, function(i) {
  tinh_vif(data_list[[i]], vars3, i)
}))

vif4 <- bind_rows(lapply(1:30, function(i) {
  tinh_vif(data_list[[i]], vars4, i)
}))

# =========================================================
# 9. TỔNG HỢP VIF
# =========================================================

tong_hop_vif <- function(vif_data) {
  
  vif_data %>%
    group_by(variable) %>%
    summarise(
      GVIF_median = median(GVIF, na.rm = TRUE),
      GVIF_max = max(GVIF, na.rm = TRUE),
      GVIF_adjusted_median =
        median(GVIF_adjusted, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(desc(GVIF_adjusted_median),
            desc(GVIF_median))
}

vif3_sorted <- tong_hop_vif(vif3)
vif4_sorted <- tong_hop_vif(vif4)

# Xem kết quả
vif3_sorted
vif4_sorted
# =========================================================
# 10. HÀM CHUẨN BỊ DỮ LIỆU BMA
# =========================================================

tao_bma_data <- function(i, crp_var) {
  
  bma_vars <- c(
    "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
    "daumangnao", "dautkdinhvi",
    "wbc", crp_var, "pct",
    "naseg", "clseg"
  )
  
  dat <- complete(imp_final2, action = i)
  
  # Bổ sung Na và Cl
  dat$naseg <- m$naseg
  dat$clseg <- m$clseg
  
  dat <- dat[, c("kqvmn", bma_vars)]
  
  # Outcome mã hóa 0 và 1
  dat$kqvmn <- as.integer(as.character(dat$kqvmn))
  
  # Chuyển biến phân loại thành factor
  factor_vars <- c(
    "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
    "daumangnao", "dautkdinhvi",
    "naseg", "clseg", crp_var
  )
  
  dat[factor_vars] <- lapply(
    dat[factor_vars],
    function(x) factor(as.character(x))
  )
  
  dat
}

# =========================================================
# 11. HÀM CHẠY BMA BOTH
# =========================================================

chay_bma_both <- function(data_bma, crp_var) {
  
  bma_vars_both <- c(
    "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
    "daumangnao", "dautkdinhvi",
    "wbc", crp_var, "pct",
    "naseg", "clseg"
  )
  
  run_bma_both <- function(dat) {
    
    BMA::bic.glm(
      reformulate(bma_vars_both, response = "kqvmn"),
      data = dat,
      glm.family = binomial(),
      strict = FALSE,
      OR = 20,
      nbest = 150,
      factor.type = TRUE,
      factor.prior.adjust = FALSE
    )
  }
  
  set.seed(123)
  
  bma_both_results <- lapply(data_bma, run_bma_both)
  
  # Tổng hợp PIP
  pip_matrix_both <- do.call(
    rbind,
    lapply(bma_both_results, function(x) {
      x$probne0
    })
  )
  
  pip_summary_both <- data.frame(
    variable = colnames(pip_matrix_both),
    PIP_mean = colMeans(pip_matrix_both, na.rm = TRUE),
    PIP_sd = apply(pip_matrix_both, 2, sd, na.rm = TRUE),
    PIP_min = apply(pip_matrix_both, 2, min, na.rm = TRUE),
    PIP_max = apply(pip_matrix_both, 2, max, na.rm = TRUE),
    PIP_ge_50 = colMeans(pip_matrix_both >= 50,
                         na.rm = TRUE) * 100,
    PIP_ge_80 = colMeans(pip_matrix_both >= 80,
                         na.rm = TRUE) * 100
  )
  
  pip_summary_both[, -1] <-
    round(pip_summary_both[, -1], 2)
  
  pip_summary_both <- pip_summary_both[
    order(-pip_summary_both$PIP_mean),
  ]
  
  list(
    results = bma_both_results,
    pip_matrix = pip_matrix_both,
    pip_summary = pip_summary_both
  )
}

# =========================================================
# 12. BMA BOTH - CRPTANG
# =========================================================

data_bma3 <- lapply(1:30, function(i) {
  tao_bma_data(i, "crptang")
})

bma3_both <- chay_bma_both(
  data_bma3,
  crp_var = "crptang"
)

pip3_both <- bma3_both$pip_summary

# Xem kết quả
print(pip3_both)

# Kiểm tra Na và Cl
pip3_both[
  pip3_both$variable %in% c("naseg", "clseg"),
]


# =========================================================
# 13. BMA BOTH - CRPELE
# =========================================================

data_bma4 <- lapply(1:30, function(i) {
  tao_bma_data(i, "crpele")
})

bma4_both <- chay_bma_both(
  data_bma4,
  crp_var = "crpele"
)

pip4_both <- bma4_both$pip_summary

# Xem kết quả
print(pip4_both)

# Kiểm tra Na và Cl
pip4_both[
  pip4_both$variable %in% c("naseg", "clseg"),
]
# =========================================================
# 14. MÔ HÌNH ĐA BIẾN CRPTANG
# =========================================================

fit_multi3 <- with(
  imp_final2,
  {
    kqvmn <- factor(
      as.character(kqvmn),
      levels = c("0", "1")
    )
    
    crptang <- factor(
      as.character(crptang),
      levels = c("0", "1")
    )
    
    glm(
      kqvmn ~ daudau + bssot + daumangnao +
        dautkdinhvi + crptang,
      family = binomial(link = "logit")
    )
  }
)

# Gộp kết quả theo Rubin's rules
pool_multi3 <- pool(fit_multi3)

# Bảng OR, KTC 95%, p-value
result_multi3 <- summary(
  pool_multi3,
  conf.int = TRUE,
  exponentiate = TRUE
)

result_multi3 <- result_multi3 %>%
  as.data.frame() %>%
  filter(term != "(Intercept)") %>%
  mutate(
    OR = round(estimate, 3),
    KTC_95 = paste0(
      round(conf.low, 3),
      " - ",
      round(conf.high, 3)
    ),
    p_value = ifelse(
      p.value < 0.001,
      "< 0.001",
      sprintf("%.3f", p.value)
    )
  ) %>%
  select(term, OR, KTC_95, p_value)

# Xuất bảng
print(result_multi3)


# =========================================================
# 15. MÔ HÌNH ĐA BIẾN CRPELE
# =========================================================

fit_multi4 <- with(
  imp_final2,
  {
    kqvmn <- factor(
      as.character(kqvmn),
      levels = c("0", "1")
    )
    
    crpele <- factor(
      as.character(crpele),
      levels = c("1", "2", "3")
    )
    
    glm(
      kqvmn ~ daudau + bssot + daumangnao +
        dautkdinhvi + crpele,
      family = binomial(link = "logit")
    )
  }
)

# Gộp kết quả theo Rubin's rules
pool_multi4 <- pool(fit_multi4)

# Bảng OR, KTC 95%, p-value
result_multi4 <- summary(
  pool_multi4,
  conf.int = TRUE,
  exponentiate = TRUE
)

result_multi4 <- result_multi4 %>%
  as.data.frame() %>%
  filter(term != "(Intercept)") %>%
  mutate(
    OR = round(estimate, 3),
    KTC_95 = paste0(
      round(conf.low, 3),
      " - ",
      round(conf.high, 3)
    ),
    p_value = ifelse(
      p.value < 0.001,
      "< 0.001",
      sprintf("%.3f", p.value)
    )
  ) %>%
  select(term, OR, KTC_95, p_value)

# Xuất bảng
print(result_multi4)