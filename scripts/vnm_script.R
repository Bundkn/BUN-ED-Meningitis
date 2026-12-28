# cài package
install.packages("tidyverse")
  library(dplyr) # để dùng mutate
  library(ggplot2)
  library(tidyr)
  library(purrr)
  library(tibble)
install.packages("psych")
  library(psych) # dùng describe
install.packages("gtsummary")
  library(gtsummary) #dùng tbl
install.packages("writexl")
  library(writexl) # ghi xlsx
install.packages("stats")
  shapiro.test()
install.packages("mice")
  library(mice) 
# Kiểm tra cấu trúc dữ liệu
str()
summary()
class()
# Mô tả toàn bộ biến
describe(m)
# phân phối shapiro 
library(dplyr)
vars <- m %>%
  select(where(is.numeric)) %>%
  names()
summary_auto <- map_dfr(vars, function(v) {
  x <- m[[v]]
  x <- x[!is.na(x)]
  
  n <- length(x)
  n_unique <- n_distinct(x)
  
  # Shapiro test an toàn
  shapiro_p <- if(n >= 3 && n_unique > 1) {
    shapiro.test(x)$p.value
  } else {
    NA_real_
  }
  
  normal <- !is.na(shapiro_p) & shapiro_p > 0.05
  
  fmt <- function(z) round(z, 1)
  
  description <- case_when(
    
    n_unique <= 1 ~ paste0(fmt(x[1]), " (constant)"),
    
    normal ~ paste0(
      fmt(mean(x)), " ± ", fmt(sd(x))
    ),
    
    TRUE ~ paste0(
      fmt(median(x)), " (",
      fmt(quantile(x, 0.25)), "–",
      fmt(quantile(x, 0.75)), ")"
    )
  )
  
  tibble(
    variable = v,
    n = n,
    unique_value = n_unique,
    shapiro_p = round(shapiro_p, 4),
    distribution = case_when(
      is.na(shapiro_p) ~ "Không đánh giá được",
      normal ~ "Phân phối chuẩn",
      TRUE ~ "Không phân phối chuẩn"
    ),
    description = description
  )
})
  print(summary_auto, n = Inf)
  write_xlsx(summary_auto,"Phanphoi_auto.xlsx")
# MÔ TẢ
  ## TẠO PHÂN LOẠI
  num_non_normal <- vars #vì toàn bộ đều không theo phân phối chuẩn
  num_normal <- c()
  ## CHỌN PHÉP KIỂM
  test_cat_auto <- function(data, variable, by, ...) {
    
    # Loại bỏ NA của biến đang kiểm định
    d <- data[, c(variable, by)]
    d <- tidyr::drop_na(d)
    
    # Tạo bảng chéo
    tab <- table(d[[variable]], d[[by]])
    
    # Không đủ nhóm để kiểm định
    if (nrow(tab) < 2 || ncol(tab) < 2) {
      return(tibble::tibble(p.value = NA_real_))
    }
    
    # Tính tần số kỳ vọng
    expected <- suppressWarnings(
      chisq.test(tab, correct = FALSE)$expected
    )
    
    # Quy tắc lựa chọn phép kiểm
    if (all(expected >= 1) &&
        mean(expected >= 5) >= 0.8) {
      
      p <- chisq.test(
        tab,
        correct = FALSE
      )$p.value
      
    } else {
      
      # Fisher cho bảng 2x2
      if (all(dim(tab) == c(2, 2))) {
        
        p <- tryCatch(
          fisher.test(tab)$p.value,
          error = function(e) {
            fisher.test(
              tab,
              simulate.p.value = TRUE,
              B = 20000
            )$p.value
          }
        )
        
      } else {
        
        # Fisher mô phỏng Monte Carlo cho bảng lớn
        p <- fisher.test(
          tab,
          simulate.p.value = TRUE,
          B = 20000
        )$p.value
      }
    }
    
    tibble::tibble(p.value = p)
  }
  # TẠO BẢNG
  tab1 <- m %>%
    select(
      kqvmn,
      all_of(factor_vars),
      all_of(num_normal),
      all_of(num_non_normal)
    ) %>%
    tbl_summary(
      by = kqvmn,
      
      statistic = list(
        all_categorical() ~ "{n} ({p}%)",
        all_of(num_normal) ~ "{mean} ± ({sd})",
        all_of(num_non_normal) ~ "{median} ({p25} - {p75})"
      ),
      
      missing = "ifany"
    ) %>%
    add_overall(last = FALSE) %>%
    add_p(
      test = list(
        all_categorical() ~ test_cat_auto,
        all_of(num_normal) ~ "t.test",
        all_of(num_non_normal) ~ "wilcox.test"
      )
    )
  ## XUẤT FILE
  write_xlsx(
    as_tibble(tab1),
    "Bang_dac_diem_lam_sang.xlsx"
  )
# tạo biến m$xoang
  m$xoang <- ifelse(m$viemxoang == 1 | m$ptxoang == 1, 1,
                    ifelse(m$viemxoang == 0 & m$ptxoang == 0, 0, NA))
  m$xoang <- factor(m$xoang, levels = c(0, 1))
  
  m %>%
    select(xoang, pct, kqvmn) %>%
    tbl_summary(
      by = kqvmn,
      digits = all_continuous() ~ 3
    ) %>%
    add_p(
      pvalue_fun = label_style_pvalue(digits = 3)
    )
  