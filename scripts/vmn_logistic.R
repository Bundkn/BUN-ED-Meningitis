# cài package
  library(dplyr)
install.packages("BMA")
  library(BMA)
# Kiểm tra số lượng NA 
vars <- c("crp", "pct")

na_summary <- data.frame(
  Bien = vars,
  So_NA = sapply(m[vars], function(x) sum(is.na(x))),
  Tong = nrow(m)
) %>%
  mutate(
    Ty_le_NA = round(So_NA / Tong * 100, 2)
  )

print(na_summary, row.names = FALSE)
# Kiểm tra vừa thiếu CRP, vừa thiếu PCT
sum(is.na(m$crp) & is.na(m$pct))
# tạo biến
## phân đoạn
# Phân nhóm Na
m$naseg <- cut(
  m$na,
  breaks = c(-Inf, 135, 150, Inf),
  labels = c("2", "1", "3"),
  right = TRUE
)

# Phân nhóm Cl
m$clseg <- cut(
  m$cl,
  breaks = c(-Inf, 96, 106, Inf),
  labels = c("2", "1", "3"),
  right = TRUE
)

# Chuyển thành factor
m$naseg <- factor(m$naseg, levels = c("1", "2", "3"))
m$clseg <- factor(m$clseg, levels = c("1", "2", "3"))
  
  # Tạo biến giảm GCS
  m$gcsgiam <- ifelse(
    m$gcs < 15, 1,
    ifelse(m$gcs == 15, 0, NA)
  )
  
  m$gcsgiam <- factor(m$gcsgiam, levels = c(0, 1))
## tạo biến tổng hợp
  tao_bien_tonghop <- function(data, vars) {
    x <- data[, vars, drop = FALSE]
    
    ketqua <- ifelse(
      rowSums(x == 1, na.rm = TRUE) > 0, 1,
      ifelse(
        rowSums(!is.na(x)) == length(vars), 0, NA
      )
    )
    
    factor(ketqua, levels = c(0, 1))
  }
  
  # Tạo biến dấu màng não
  m$daumangnao <- tao_bien_tonghop(
    m, c("coguong", "kernig", "brudzinski")
  )
  
  # Tạo biến dấu thần kinh khu trú
  m$dautkdinhvi <- tao_bien_tonghop(
    m, c("liet12", "liet2duoi", "lietmat", "lietvannhan")
  )
  
  # Kiểm tra kết quả
  table(m$daumangnao, useNA = "ifany")
  table(m$dautkdinhvi, useNA = "ifany")
  table(m$naseg, useNA = "ifany")
  table(m$clseg, useNA = "ifany")
  table(m$gcsgiam, useNA = "ifany")

# bù dữ liệu thiếu bằng MICE
  library(mice)
  library(dplyr)  
  
  mi_vars <- c(
    "kqvmn",
    "tuoi", "gioitinh",
    "daudau", "bssot", "nonoi", "dtd",
    "gcsgiam", "daumangnao", "dautkdinhvi",
    "wbc", "crp", "pct", "na", "cl",
    "egfr"
  )
  
  data_mi <- m[, mi_vars, drop = FALSE]

  # 1. Khởi tạo lại MICE từ data_mi hiện tại
  ini <- mice(data_mi, maxit = 0, printFlag = FALSE)
  
  # 2. Tạo phương pháp nội suy
  meth <- ini$method
  meth[] <- ""
  meth["crp"] <- "pmm"
  meth["pct"] <- "pmm"
  
  # 3. Tạo lại predictorMatrix
  pred <- ini$predictorMatrix
  pred[,] <- 0
  
  pred["crp", ] <- 1
  pred["pct", ] <- 1
  
  diag(pred) <- 0
  
  # 4. Kiểm tra
  rownames(pred)
  pred[c("crp", "pct"), ]
  
  # 5. Chạy MICE
  set.seed(123)
  imp_final <- mice(
    data_mi,
    m = 30,
    maxit = 20,
    method = meth,
    predictorMatrix = pred,
    printFlag = TRUE
  )
  
# ĐƠN BIẾN
  # tạo u_vars tập biến chạy đơn biến
  u_vars <- c(
    "gioitinh", "bmi", "tuoi",
    "daudau", "bssot", "nhinmo", "soanhsang", "giamthinhluc", "nonoi",
    "bsrlyt", "cogiat", "dtd",
    "cushing", "stroke", "tcvmn", "xoang", "ptsonao", "hiv", "ungthu",
    "daumangnao", "dautkdinhvi", "caubangquang",
    "tst", "hatt", "hatr", "rr", "tem", "gcs",
    "wbc", "neu", "lym", "eos", "hb", "plt", "egfr",
    "ast", "alt", "na", "ka", "cl", "crp", "pct",
    "naseg", "clseg", "gcsgiam"
  )
  run_logistic_uni <- function(imp_final, m, u_vars) {
    
    results <- list()
    
    for (v in u_vars) {
      
      tryCatch({
        
        # CRP và PCT: phân tích bằng MICE
        if (v %in% c("crp", "pct")) {
          
          fit <- with(
            imp_final,
            glm(
              reformulate(v, response = "kqvmn"),
              family = binomial
            )
          )
          
          pooled <- pool(fit)
          
          tb <- summary(
            pooled,
            conf.int = TRUE,
            exponentiate = TRUE
          )
          
          method <- "MICE"
          
        } else {
          
          # Các biến còn lại: dữ liệu gốc
          fit <- glm(
            reformulate(v, response = "kqvmn"),
            data = m,
            family = binomial
          )
          
          tb <- broom::tidy(
            fit,
            conf.int = TRUE,
            exponentiate = TRUE
          )
          
          method <- "Original data"
        }
        
        tb <- as.data.frame(tb)
        tb$variable <- v
        tb$method <- method
        
        results[[v]] <- tb
        
      }, error = function(e) {
        
        message("Lỗi biến ", v, ": ", conditionMessage(e))
        
      })
    }
    
    bind_rows(results)
  }
# chạy phân tích 
  donbien <- run_logistic_uni(
    imp_final = imp_final,
    m = m,
    u_vars = u_vars
  )
# tạo bảng kết quả
  donbien_final <- donbien %>%
    filter(term != "(Intercept)") %>%
    mutate(
      OR = round(estimate, 3),
      KTC_95 = paste0(
        round(conf.low, 3), " - ",
        round(conf.high, 3)
      ),
      p_value = ifelse(
        p.value < 0.001,
        "< 0.001",
        sprintf("%.3f", p.value)
      )
    ) %>%
    select(variable, term, method, OR, KTC_95, p_value)
  
  base::print(donbien_final, row.names = FALSE)
  # Số biến đã phân tích
  length(unique(donbien$variable))
  
  # Số kết quả theo phương pháp
  table(donbien$method)
  
  # Biến chưa có kết quả
  setdiff(u_vars, unique(donbien$variable))
  
  # Hàm tính global p-value
  get_global_p <- function(v) {
    dat <- m[, c("kqvmn", v), drop = FALSE]
    dat[[v]] <- droplevels(as.factor(dat[[v]]))
    
    fit_null <- glm(kqvmn ~ 1, data = dat, family = binomial)
    fit_full <- glm(
      reformulate(v, response = "kqvmn"),
      data = dat,
      family = binomial
    )
    
    anova(fit_null, fit_full, test = "LRT")$`Pr(>Chi)`[2]
  }
  
  # Tính global p-value cho naseg và clseg
  global_p <- data.frame(
    variable = c("naseg", "clseg"),
    global_p = c(
      get_global_p("naseg"),
      get_global_p("clseg")
    )
  )
  
  # Định dạng p-value
  global_p$global_p <- ifelse(
    global_p$global_p < 0.001,
    "< 0.001",
    sprintf("%.3f", global_p$global_p)
  )
  
  global_p
  # ghép bảng
  donbien_final <- donbien_final %>%
    left_join(global_p, by = "variable")
# ĐA BIẾN
  # Tạo 2 mô hình liên tục và phân đoạn của Na, Cl
  # Mô hình 1: Na và Cl liên tục
  vars1 <- c(
    "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
    "daumangnao", "dautkdinhvi", "wbc", "crp", "pct", "na", "cl"
  )
  
  # Mô hình 2: Na và Cl phân nhóm
  vars2 <- c(
    "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
    "daumangnao", "dautkdinhvi", "wbc", "crp", "pct",
    "naseg", "clseg"
  )
  # chuẩn bị data từ nội suy
  library(mice)
  library(dplyr)
  library(car)
  
  # Tạo dữ liệu cho từng lần nội suy
  tao_data_mi <- function(i) {
    dat <- complete(imp_final, action = i)
    
    # Bổ sung biến phân nhóm từ dữ liệu gốc
    dat$naseg <- m$naseg
    dat$clseg <- m$clseg
    
    dat
  }
  
  # Tạo danh sách 30 bộ dữ liệu
  data_list <- lapply(1:30, tao_data_mi)
  
# Kiểm tra tương quan
  # Chuyển biến về dạng số để tính tương quan
  chuyen_so <- function(dat, vars) {
    x <- dat[, vars, drop = FALSE]
    
    x[] <- lapply(x, function(z) {
      as.numeric(as.character(z))
    })
    
    x
  }
  
  # Tính ma trận tương quan
  cor1 <- lapply(data_list, function(dat) {
    x <- chuyen_so(dat, vars1)
    cor(x, method = "spearman", use = "pairwise.complete.obs")
  })
  
  cor2 <- lapply(data_list, function(dat) {
    x <- chuyen_so(dat, vars2)
    cor(x, method = "spearman", use = "pairwise.complete.obs")
  })
  
  # Lấy ma trận tương quan trung vị của 30 bộ dữ liệu
  cor1_median <- apply(
    simplify2array(cor1), c(1, 2), median, na.rm = TRUE
  )
  
  cor2_median <- apply(
    simplify2array(cor2), c(1, 2), median, na.rm = TRUE
  )
  
  # Xem kết quả
  round(cor1_median, 3)
  round(cor2_median, 3)
  
  # sắp xếp kết quả
  # Hàm chuyển ma trận tương quan thành bảng các cặp biến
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
  
  # Mô hình 1
  cor1_sorted <- sap_xep_cor(cor1_median)
  
  # Mô hình 2
  cor2_sorted <- sap_xep_cor(cor2_median)
  
  # Xem kết quả
  cor1_sorted
  cor2_sorted
# Kiểm tra đa cộng tuyến
  # Hàm tính VIF/GVIF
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
  
  # Mô hình 1
  vif1 <- bind_rows(lapply(1:30, function(i) {
    tinh_vif(data_list[[i]], vars1, i)
  }))
  
  # Mô hình 2
  vif2 <- bind_rows(lapply(1:30, function(i) {
    tinh_vif(data_list[[i]], vars2, i)
  }))
  
  # Tổng hợp kết quả
  vif1_summary <- vif1 %>%
    group_by(variable) %>%
    summarise(
      GVIF_median = median(GVIF, na.rm = TRUE),
      GVIF_max = max(GVIF, na.rm = TRUE),
      GVIF_adjusted_median = median(GVIF_adjusted, na.rm = TRUE),
      .groups = "drop"
    )
  
  vif2_summary <- vif2 %>%
    group_by(variable) %>%
    summarise(
      GVIF_median = median(GVIF, na.rm = TRUE),
      GVIF_max = max(GVIF, na.rm = TRUE),
      GVIF_adjusted_median = median(GVIF_adjusted, na.rm = TRUE),
      .groups = "drop"
    )
  
  vif1_summary
  vif2_summary
  
  # sắp xếp lại theo thứ tự giảm dần
  # Mô hình 1
  vif1_sorted <- vif1_summary %>%
    arrange(desc(GVIF_adjusted_median), desc(GVIF_median))
  
  # Mô hình 2
  vif2_sorted <- vif2_summary %>%
    arrange(desc(GVIF_adjusted_median), desc(GVIF_median))
  
  # Xem kết quả
  vif1_sorted
  vif2_sorted

# BMA
  bma_vars <- c(
    "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
    "daumangnao", "dautkdinhvi",
    "wbc", "crp", "pct",
    "naseg", "clseg"
  )
  # Chuẩn bị dữ liệu
  tao_bma_data <- function(i) {
    
    dat <- complete(imp_final, action = i)
    
    # Bổ sung 2 biến phân nhóm từ dữ liệu gốc
    dat$naseg <- m$naseg
    dat$clseg <- m$clseg
    
    dat <- dat[, c("kqvmn", bma_vars)]
    
    # Đảm bảo outcome mã hóa 0 và 1
    dat$kqvmn <- as.integer(as.character(dat$kqvmn))
    
    # Chuyển các biến phân loại thành factor
    factor_vars <- c(
      "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
      "daumangnao", "dautkdinhvi", "naseg", "clseg"
    )
    
    dat[factor_vars] <- lapply(
      dat[factor_vars],
      function(x) factor(as.character(x))
    )
    
    dat
  }
  
  data_bma <- lapply(1:30, tao_bma_data)
  
  # kiểm tra lại data trước chạy bma
  str(data_bma[[1]])
  table(data_bma[[1]]$kqvmn)
  table(data_bma[[1]]$naseg)
  table(data_bma[[1]]$clseg)
  # kiểm tra phân bố naseg, clseg và kết cục
    ## Số kết cục 0 và 1 trong từng nhóm Na
    table(data_bma[[1]]$naseg, data_bma[[1]]$kqvmn)
    ## Số kết cục 0 và 1 trong từng nhóm Cl
    table(data_bma[[1]]$clseg, data_bma[[1]]$kqvmn)
# chạy với Cl only
    bma_vars_cl <- c(
      "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
      "daumangnao", "dautkdinhvi",
      "wbc", "crp", "pct", "clseg"
    )
    
    run_bma_cl <- function(dat) {
      
      BMA::bic.glm(
        reformulate(bma_vars_cl, response = "kqvmn"),
        data = dat,
        glm.family = binomial(),
        factor.type = TRUE,
        factor.prior.adjust = FALSE,
        strict = FALSE,
        OR = 20,
        nbest = 150
      )
    }
    
    set.seed(123)
    
    bma_cl_results <- lapply(data_bma, run_bma_cl)
# bma với cả 2
    bma_vars_both <- c(
      "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
      "daumangnao", "dautkdinhvi",
      "wbc", "crp", "pct", "naseg", "clseg"
    )
    
    run_bma_both <- function(dat) {
      
      BMA::bic.glm(
        reformulate(bma_vars_both, response = "kqvmn"),
        data = dat,
        glm.family = binomial(),
        factor.type = TRUE,
        factor.prior.adjust = FALSE,
        strict = FALSE,
        OR = 20,
        nbest = 150
      )
    }
    
    set.seed(123)
    
    bma_both_results <- lapply(data_bma, run_bma_both)
# trả kết quả
    summary(bma_cl_results[[1]])
    summary(bma_both_results[[1]])
# chạy trên 30 bộ đã mice
    ## mô hình cl
    bma_vars_cl <- c(
      "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
      "daumangnao", "dautkdinhvi",
      "wbc", "crp", "pct", "clseg"
    )
    
    run_bma_cl <- function(dat) {
      BMA::bic.glm(
        reformulate(bma_vars_cl, response = "kqvmn"),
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
    
    bma_cl_results <- lapply(
      data_bma,
      run_bma_cl
    )
    # Số bộ dữ liệu
    length(bma_cl_results)
    
    # Số mô hình được chọn trong mỗi lần chạy
    sapply(bma_cl_results, function(x) x$n.models)
    
    # Số quan sát được lưu trong mỗi lần chạy
    sapply(bma_cl_results, function(x) length(x$y))
    
    # Số biến bị loại
    sapply(bma_cl_results, function(x) x$dropped)
    
    # tính pip tổng hợp
    pip_matrix <- do.call(
      rbind,
      lapply(bma_cl_results, function(x) {
        x$probne0
      })
    )
    
    pip_summary <- data.frame(
      variable = colnames(pip_matrix),
      PIP_mean = colMeans(pip_matrix, na.rm = TRUE),
      PIP_sd = apply(pip_matrix, 2, sd, na.rm = TRUE),
      PIP_min = apply(pip_matrix, 2, min, na.rm = TRUE),
      PIP_max = apply(pip_matrix, 2, max, na.rm = TRUE)
    )
    
    pip_summary <- pip_summary[
      order(-pip_summary$PIP_mean),
    ]
    
    pip_summary
    # đánh giá độ ổn định
    # Tính tỷ lệ số lần PIP đạt ngưỡng
    pip_ge_50 <- colMeans(pip_matrix >= 50, na.rm = TRUE) * 100
    pip_ge_80 <- colMeans(pip_matrix >= 80, na.rm = TRUE) * 100
    
    # Ghép theo đúng tên biến
    pip_summary$PIP_ge_50 <- pip_ge_50[
      match(pip_summary$variable, names(pip_ge_50))
    ]
    
    pip_summary$PIP_ge_80 <- pip_ge_80[
      match(pip_summary$variable, names(pip_ge_80))
    ]
    
    pip_summary
# bma mô hình có cả naseg và clseg
    # 1. Khai báo biến ứng viên
    bma_vars_both <- c(
      "daudau", "bssot", "nonoi", "dtd", "gcsgiam",
      "daumangnao", "dautkdinhvi",
      "wbc", "crp", "pct",
      "naseg", "clseg"
    )
    
    # 2. Hàm chạy BMA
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
    
    # 3. Chạy BMA trên 30 bộ dữ liệu
    set.seed(123)
    bma_both_results <- lapply(data_bma, run_bma_both)
    
    # 4. Tổng hợp PIP
    pip_matrix_both <- do.call(
      rbind,
      lapply(bma_both_results, function(x) x$probne0)
    )
    
    pip_summary_both <- data.frame(
      variable = colnames(pip_matrix_both),
      PIP_mean = colMeans(pip_matrix_both),
      PIP_sd = apply(pip_matrix_both, 2, sd),
      PIP_min = apply(pip_matrix_both, 2, min),
      PIP_max = apply(pip_matrix_both, 2, max),
      PIP_ge_50 = colMeans(pip_matrix_both >= 50) * 100,
      PIP_ge_80 = colMeans(pip_matrix_both >= 80) * 100
    )
    
    # 5. Sắp xếp theo PIP giảm dần
    pip_summary_both[, -1] <- round(pip_summary_both[, -1], 2)
    print(pip_summary_both)
    
    cat("\nPIP của Na và Cl:\n")
    print(
      pip_summary_both[
        pip_summary_both$variable %in% c("naseg", "clseg"),
      ]
    )
# code đa biến
    install.packages("broom")
    
    # 1. Xây dựng mô hình logistic đa biến trên 30 bộ dữ liệu MICE
    
    fit_multi <- with(
      imp_final,
      {
        # Đảm bảo kết cục có 0 là nhóm tham chiếu, 1 là nhóm biến cố
        kqvmn <- factor(as.character(kqvmn), levels = c("0", "1"))
        
        glm(
          kqvmn ~ daudau + bssot + daumangnao +
            dautkdinhvi + crp,
          family = binomial(link = "logit")
        )
      }
    )
    
    # 2. Gộp kết quả theo Rubin's rules
    pool_multi <- pool(fit_multi)
    
    # 3. Trích xuất kết quả OR và KTC 95%
    result_multi <- summary(
      pool_multi,
      conf.int = TRUE,
      exponentiate = TRUE
    )
    
    
    # 4. Tạo bảng OR, KTC 95%, p-value
    result_multi <- result_multi %>%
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
    
    # 5. Xuất kết quả
    print(result_multi)
    