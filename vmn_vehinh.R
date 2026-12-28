# Vẽ BMA
library(ggplot2)
library(dplyr)

# 1. Ánh xạ nhãn tiếng Việt cho từng biến
nhan_bien <- c(
  "daudau1"      = "Đau đầu",
  "bssot1"       = "Sốt",
  "clseg2"       = "Cl < 96",
  "crp"          = "CRP",
  "daumangnao1"  = "Dấu màng não",
  "dautkdinhvi1" = "Dấu TK định vị",
  "wbc"          = "WBC",
  "gcsgiam1"     = "GCS < 15",
  "naseg3"       = "Na > 150",
  "dtd1"         = "Đái tháo đường",
  "nonoi1"       = "Nôn ói",
  "clseg3"       = "Cl > 106",
  "naseg2"       = "Na < 135",
  "pct"          = "PCT"
)

# 2. Chuẩn bị dữ liệu (dùng nhan_bien[Bien] thay cho recode)
df_plot <- bma_pip_table %>%
  mutate(
    Label = unname(nhan_bien[as.character(Bien)]),
    Label = reorder(Label, PIP)
  )

# 3. Vẽ biểu đồ cột ngang chuyển màu Xanh lá (0%) -> Đỏ (100%)
p_bma <- ggplot(df_plot, aes(x = PIP, y = Label, fill = PIP)) +
  geom_col(width = 0.72, color = "grey30", linewidth = 0.25) +
  geom_text(
    aes(label = sprintf("%.1f%%", PIP)),
    hjust = -0.15,
    size = 3.6,
    color = "black"
  ) +
  scale_fill_gradient2(
    low = "#1A9850",
    mid = "#FEE08B",
    high = "#D73027",
    midpoint = 50,
    limits = c(0, 100),
    name = "PIP (%)"
  ) +
  scale_x_continuous(
    limits = c(0, 112),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  labs(
    x = "Xác suất hậu nghiệm đưa vào mô hình - PIP (%)",
    y = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.y = element_text(color = "black", face = "bold"),
    axis.text.x = element_text(color = "black"),
    legend.position = "right",
    panel.grid.major.x = element_line(color = "grey90", linetype = "dashed")
  )

print(p_bma)
# 4. Xuất file ảnh 300 dpi (tùy chọn)
ggsave("BMA_PIP_heatmap.png", plot = p_bma, width = 8, height = 5.5, dpi = 300)


# ==============================================================================
# CẬP NHẬT MỚI: VẼ ROC & BOOTSTRAP ĐỒNG BỘ HOÀN TOÀN VỚI MULTINOM + crp_10
# ==============================================================================
library(nnet)
library(pROC)
library(dplyr)
library(ragg)

# ------------------------------------------------------------------------------
# A. VẼ HÌNH ROC (Đã đổi sang crp_10 & lưu tên file mới: auc_plot_new.png)
# ------------------------------------------------------------------------------
model_names <- c(
  "Đa biến",
  "Đau đầu",
  "Sốt",
  "Cl < 96",
  "CRP",
  "Dấu màng não",
  "Dấu thần kinh định vị"
)

roc_colors <- c(
  "#D62728", # Đa biến (Đỏ)
  "#1F77B4", # Đau đầu
  "#FF7F0E", # Sốt
  "#E377C2", # Cl < 96
  "#17BECF", # CRP
  "#2CA02C", # Dấu màng não
  "#9467BD"  # Dấu thần kinh định vị
)

spec_grid <- seq(0, 1, length.out = 200)

tinh_roc_cap <- function(imp_list, target_class = "1") {
  m <- length(imp_list)
  auc_mat <- matrix(NA, nrow = m, ncol = length(model_names),
                    dimnames = list(NULL, model_names))
  pval_mat <- matrix(NA, nrow = m, ncol = length(model_names) - 1,
                     dimnames = list(NULL, model_names[-1]))
  sens_list <- lapply(model_names, function(x) matrix(NA, nrow = m, ncol = length(spec_grid)))
  names(sens_list) <- model_names
  
  for (i in seq_len(m)) {
    d <- imp_list[[i]]
    idx <- as.character(d$loaivmn) %in% c("0", target_class)
    y_bin <- ifelse(as.character(d$loaivmn[idx]) == target_class, 1, 0)
    
    # Đã đồng bộ sang crp_10
    fit_multi <- multinom(
      loaivmn ~ daudau + bssot + crp_10 + clseg + daumangnao + dautkdinhvi,
      data = d, maxit = 500, trace = FALSE
    )
    prob_mat <- predict(fit_multi, type = "probs")[idx, ]
    pred_full <- prob_mat[, target_class] / (prob_mat[, "0"] + prob_mat[, target_class])
    
    get_pair_prob <- function(formula) {
      pm <- predict(multinom(formula, data = d, maxit = 500, trace = FALSE), type = "probs")[idx, ]
      pm[, target_class] / (pm[, "0"] + pm[, target_class])
    }
    
    preds <- list(
      "Đa biến"              = pred_full,
      "Đau đầu"              = get_pair_prob(loaivmn ~ daudau),
      "Sốt"                  = get_pair_prob(loaivmn ~ bssot),
      "Cl < 96"              = get_pair_prob(loaivmn ~ clseg),
      "CRP"                  = get_pair_prob(loaivmn ~ crp_10), # Đã đổi sang crp_10
      "Dấu màng não"         = get_pair_prob(loaivmn ~ daumangnao),
      "Dấu thần kinh định vị" = get_pair_prob(loaivmn ~ dautkdinhvi)
    )
    
    roc_full <- roc(y_bin, preds[["Đa biến"]], quiet = TRUE)
    auc_mat[i, "Đa biến"] <- as.numeric(auc(roc_full))
    sens_list[["Đa biến"]][i, ] <- coords(roc_full, x = spec_grid, input = "specificity",
                                          ret = "sensitivity", transpose = FALSE)[, 1]
    
    for (nm in model_names[-1]) {
      r_single <- roc(y_bin, preds[[nm]], quiet = TRUE)
      auc_mat[i, nm] <- as.numeric(auc(r_single))
      sens_list[[nm]][i, ] <- coords(r_single, x = spec_grid, input = "specificity",
                                     ret = "sensitivity", transpose = FALSE)[, 1]
      pval_mat[i, nm] <- roc.test(roc_full, r_single, method = "delong")$p.value
    }
  }
  
  list(
    auc_mean  = colMeans(auc_mat),
    p_median  = apply(pval_mat, 2, median),
    sens_mean = lapply(sens_list, colMeans)
  )
}

res_1vs0 <- tinh_roc_cap(imp_list, target_class = "1")
res_2vs0 <- tinh_roc_cap(imp_list, target_class = "2")

ve_khung_roc <- function(res, title_text) {
  legend_labels <- sapply(model_names, function(nm) {
    auc_val <- res$auc_mean[nm]
    if (nm == "Đa biến") {
      sprintf("%s (AUC = %.3f)", nm, auc_val)
    } else {
      p_val <- res$p_median[nm]
      p_txt <- ifelse(p_val < 0.001, "< 0,001", sprintf("= %.3f", p_val))
      sprintf("%s (AUC = %.3f; DeLong p %s)", nm, auc_val, p_txt)
    }
  })
  
  plot(
    1 - spec_grid, res$sens_mean[["Đa biến"]],
    type = "l", lwd = 3, col = roc_colors[1],
    xlim = c(0, 1), ylim = c(0, 1),
    xlab = "1 - Độ đặc hiệu", ylab = "Độ nhạy",
    main = title_text, asp = 1,
    cex.main = 1.05, cex.lab = 1.0
  )
  abline(a = 0, b = 1, lty = 2, col = "gray60", lwd = 1.5)
  
  for (j in 2:length(model_names)) {
    nm <- model_names[j]
    lines(1 - spec_grid, res$sens_mean[[nm]], col = roc_colors[j], lwd = 2)
  }
  
  legend(
    "bottomright", legend = legend_labels, col = roc_colors,
    lwd = c(3, rep(2, length(model_names) - 1)),
    cex = 0.68, bty = "n"
  )
}

# Xuất file ảnh mới
agg_png(
  "auc_plot_new.png",
  width = 7200, height = 3800, units = "px", res = 600, background = "white"
)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1.5))
ve_khung_roc(res_1vs0, "A. VMN mủ hoặc lao vs Không VMN")
ve_khung_roc(res_2vs0, "B. VMN virus, nấm hoặc tăng eos vs Không VMN")
dev.off()

cat("--- AUC TRUNG BÌNH TRÊN HÌNH ---\n")
print(round(res_1vs0$auc_mean, 3))
print(round(res_2vs0$auc_mean, 3))

# ==============================================================================
# FOREST ĐƠN BIẾN
# ==============================================================================
library(dplyr)
library(ggplot2)
library(grid)

# 1. Thiết lập giới hạn trục X và vị trí cột chữ OR (95% CI)
x_min <- 0.1
x_max <- 20
x_text_pos  <- x_max * 1.35
x_panel_max <- x_max * 55

# 2. Ánh xạ tên biến sang nhãn tiếng Việt
label_map <- c(
  "gioitinh"      = "Giới nữ",
  "gioitinh1"     = "Giới nữ",
  "gioitinh2"     = "Giới nữ",
  "gioitinhNữ"    = "Giới nữ",
  "bmi"           = "BMI",
  "tuoi"          = "Tuổi",
  "daudau1"       = "Đau đầu",
  "bssot1"        = "Sốt",
  "giamthinhluc1" = "Giảm thính lực",
  "nonoi1"        = "Nôn ói",
  "daumangnao1"   = "Dấu màng não",
  "dautkdinhvi1"  = "Dấu TK định vị",
  "gcsgiam1"      = "GCS < 15",
  "wbc"           = "WBC",
  "crp"           = "CRP",
  "pct"           = "PCT",
  "clseg2"        = "Cl < 96",
  "clseg3"        = "Cl > 106"
)

var_order <- c(
  "Giới nữ", "BMI", "Tuổi", "Đau đầu", "Sốt", "Giảm thính lực",
  "Nôn ói", "Dấu màng não", "Dấu TK định vị", "GCS < 15",
  "WBC", "CRP", "PCT", "Cl < 96", "Cl > 106"
)

# 3. Chuẩn bị dữ liệu
df_forest <- result_uni_raw %>%
  filter(HeSo %in% names(label_map)) %>%
  mutate(
    Label = unname(label_map[HeSo]),
    Label = factor(Label, levels = rev(var_order)),
    SoSanh_label = factor(
      SoSanh,
      levels = c("1", "2"),
      labels = c("VMN mủ hoặc lao vs Không VMN", "VMN virus, nấm hoặc tăng eos vs Không VMN")
    ),
    Sig = ifelse(P_value < 0.05, "p < 0.05", "p ≥ 0.05"),
    OR_text = sprintf("%.2f (%.2f - %.2f)", OR, KTC95_duoi, KTC95_tren),
    ci_low_plot  = pmax(KTC95_duoi, x_min),
    ci_high_plot = pmin(KTC95_tren, x_max),
    cut_left  = KTC95_duoi < x_min,
    cut_right = KTC95_tren > x_max,
    or_plot = pmin(pmax(OR, x_min), x_max)
  )

# 4. Vẽ Forest plot hoàn chỉnh
p_forest <- ggplot(df_forest, aes(y = Label, color = Sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey45", linewidth = 0.6) +
  geom_vline(xintercept = x_max * 1.15, linetype = "solid", color = "grey85", linewidth = 0.5) +
  
  # Đoạn thẳng CI chính
  geom_segment(
    aes(x = ci_low_plot, xend = ci_high_plot, yend = Label),
    linewidth = 0.75
  ) +
  
  # Mũi tên trái
  geom_segment(
    data = df_forest %>% filter(cut_left),
    aes(x = x_min * 1.15, xend = x_min, yend = Label),
    linewidth = 0.75,
    arrow = arrow(length = unit(0.16, "cm"), type = "closed", ends = "last")
  ) +
  
  # Mũi tên phải
  geom_segment(
    data = df_forest %>% filter(cut_right),
    aes(x = x_max * 0.87, xend = x_max, yend = Label),
    linewidth = 0.75,
    arrow = arrow(length = unit(0.16, "cm"), type = "closed", ends = "last")
  ) +
  
  # Chấm OR
  geom_point(aes(x = or_plot), size = 2.8) +
  
  # Nhãn OR (95% CI) cỡ chữ to rõ
  geom_text(
    aes(x = x_text_pos, label = OR_text),
    hjust = 0, size = 4.0, color = "black", show.legend = FALSE
  ) +
  
  # Trục logarit
  scale_x_log10(
    breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10, 20),
    labels = c("0.1", "0.2", "0.5", "1", "2", "5", "10", "20")
  ) +
  coord_cartesian(xlim = c(x_min, x_panel_max), clip = "off") +
  
  # Màu đỏ gạch và xanh navy
  scale_color_manual(
    values = c("p < 0.05" = "#C0392B", "p ≥ 0.05" = "#1B4F72"),
    name = "Ý nghĩa thống kê"
  ) +
  facet_wrap(~ SoSanh_label, ncol = 2) +
  labs(
    x = "OR (95% CI)",
    y = NULL,
    title = "Forest plot hồi quy đa thức đơn biến"
  ) +
  theme_bw(base_size = 13) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "#D9E1F2", color = "grey60"),
    strip.text = element_text(face = "bold", size = 13),
    axis.text.y = element_text(face = "bold", color = "black", size = 12),
    axis.text.x = element_text(size = 11),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    panel.spacing = unit(1.2, "lines")
  )

print(p_forest)

# 5. Lưu file ảnh
ggsave(
  "forest_dathuc_donbien_OR.png",
  plot = p_forest,
  width = 13, height = 7.2, dpi = 300
)