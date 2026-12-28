# 1. NẠP CÁC THƯ VIỆN CẦN THIẾT
library(dplyr)
library(tidyr)
library(tibble)
library(gtsummary)
library(writexl)

# 2. MÔ TẢ & PHÂN LOẠI BIẾN
# Đảm bảo biến phân nhóm là factor 3 mức
m <- m %>%
  mutate(loaivmn = as.factor(loaivmn))

# Lấy các biến numeric nhưng loại trừ các biến đã khai báo là factor hoặc biến nhóm
vars <- m %>%
  select(where(is.numeric), -any_of(c("loaivmn", "kqvmn", factor_vars))) %>%
  names()

num_non_normal <- vars # Toàn bộ không theo phân phối chuẩn
num_normal <- c()

# 3. HÀM TỰ ĐỘNG CHỌN PHÉP KIỂM CHO BIẾN PHÂN LOẠI (Dùng được cho cả 2 và 3 mức)
test_cat_auto <- function(data, variable, by, ...) {
  d <- data[, c(variable, by)]
  d <- tidyr::drop_na(d)
  
  tab <- table(d[[variable]], d[[by]])
  
  if (nrow(tab) < 2 || ncol(tab) < 2) {
    return(tibble::tibble(p.value = NA_real_))
  }
  
  expected <- suppressWarnings(
    chisq.test(tab, correct = FALSE)$expected
  )
  
  if (all(expected >= 1) && mean(expected >= 5) >= 0.8) {
    p <- chisq.test(tab, correct = FALSE)$p.value
  } else {
    if (all(dim(tab) == c(2, 2))) {
      p <- tryCatch(
        fisher.test(tab)$p.value,
        error = function(e) {
          fisher.test(tab, simulate.p.value = TRUE, B = 20000)$p.value
        }
      )
    } else {
      # Với bảng 3 cột (loaivmn 3 mức), code tự động chạy nhánh này khi kỳ vọng nhỏ
      p <- fisher.test(tab, simulate.p.value = TRUE, B = 20000)$p.value
    }
  }
  
  tibble::tibble(p.value = p)
}

# 4. TẠO BẢNG SO SÁNH 3 NHÓM (loaivmn)
tab1 <- m %>%
  select(
    loaivmn,
    all_of(factor_vars),
    all_of(num_normal),
    all_of(num_non_normal)
  ) %>%
  tbl_summary(
    by = loaivmn,
    statistic = list(
      all_categorical() ~ "{n} ({p}%)",
      all_of(num_normal) ~ "{mean} ± {sd}",
      all_of(num_non_normal) ~ "{median} ({p25} - {p75})"
    ),
    missing = "ifany"
  ) %>%
  add_overall(last = FALSE) %>%
  add_p(
    test = list(
      all_categorical() ~ test_cat_auto,
      all_of(num_normal) ~ "oneway.test",     # Đã đổi từ t.test sang ANOVA
      all_of(num_non_normal) ~ "kruskal.test" # Đã đổi từ wilcox.test sang Kruskal-Wallis
    )
  )

# 5. XUẤT FILE EXCEL
write_xlsx(
  as_tibble(tab1),
  "Bang_dac_diem_lam_sang_2.xlsx"
)

m %>%
  select(gcsgiam, pct,bitp, loaivmn) %>%
  tbl_summary(
    by = loaivmn,
    digits = all_continuous() ~ 3
  ) %>%
  add_p(
    pvalue_fun = label_style_pvalue(digits = 3)
  )
# tính tỉ lệ các loại VMN
library(gtsummary)

m %>%
  select(vmn) %>%
  tbl_summary(
    statistic = vmn ~ "{n} ({p}%)",
    digits = vmn ~ c(1, 1), # n làm tròn 0 số, % làm tròn 1 số lẻ
    missing = "no"          # Ẩn dòng NA, chỉ hiện % hợp lệ
  )

# Phân tích nhóm VMN
library(dplyr)
library(tidyr)
library(tibble)
library(writexl)

# 1. CHUẨN HÓA DỮ LIỆU & TẠO CÁC BIẾN PHÂN TÍCH
df_vmn <- m %>%
  # Ép kiểu về character để so sánh an toàn bất kể biến gốc là factor hay numeric
  mutate(
    across(c(vmn, vkdnt, laodnt, namdnt, virusdnt), as.character)
  ) %>%
  # Chỉ giữ lại nhóm có viêm màng não (vmn từ 1 đến 5)
  filter(vmn %in% c("1", "2", "3", "4", "5")) %>%
  mutate(
    # Đặt nhãn chuẩn cho nhóm VMN (xếp giảm dần: Mủ, Virus, Lao, Tăng eos, Nấm)
    nhom_vmn = factor(
      vmn,
      levels = c("1", "3", "2", "5", "4"),
      labels = c(
        "Viêm màng não mủ",
        "Viêm màng não virus",
        "Viêm màng não lao",
        "Viêm màng não tăng bạch cầu ái toan",
        "Viêm màng não nấm"
      )
    ),
    
    # Xác định ca có tìm thấy căn nguyên vi sinh hay không
    co_can_nguyen = case_when(
      vkdnt %in% as.character(1:9) |
        laodnt %in% c("1", "2") |
        namdnt %in% c("1", "2") |
        virusdnt %in% c("1", "2", "3", "4") ~ 1,
      TRUE ~ 0
    ),
    
    # Gán tên tác nhân vi sinh chi tiết
    tac_nhan = case_when(
      # Nhóm vi khuẩn
      vkdnt == "1" ~ "Streptococcus suis",
      vkdnt == "2" ~ "Staphylococcus spp.",
      vkdnt == "3" ~ "Streptococcus spp.",
      vkdnt == "4" ~ "Leptospira spp.",
      vkdnt == "5" ~ "Enterobacter aerogenes",
      vkdnt == "6" ~ "Escherichia coli",
      vkdnt == "7" ~ "Enterococcus faecalis",
      vkdnt == "8" ~ "Klebsiella pneumoniae",
      vkdnt == "9" ~ "Listeria monocytogenes",
      
      # Nhóm lao (Xpert hoặc PCR dương)
      laodnt %in% c("1", "2") ~ "Mycobacterium tuberculosis",
      
      # Nhóm virus
      virusdnt == "1" ~ "Varicella-zoster virus (VZV)",
      virusdnt == "2" ~ "Herpes simplex virus (HSV)",
      virusdnt == "3" ~ "Cytomegalovirus (CMV)",
      virusdnt == "4" ~ "Human enterovirus (HEV)",
      
      # Nhóm nấm
      namdnt == "1" ~ "Cryptococcus neoformans",
      namdnt == "2" ~ "Cryptococcus gattii",
      
      TRUE ~ NA_character_
    )
  )

# 2. TÍNH TỔNG HỢP THEO TỪNG NHÓM VMN (n = 229)
bang_nhom <- df_vmn %>%
  group_by(nhom_vmn) %>%
  summarise(
    so_ca = n(),
    ty_le_nhom = round(so_ca / nrow(df_vmn) * 100, 1),
    co_cn = sum(co_can_nguyen == 1),
    ty_le_co_cn = round(co_cn / so_ca * 100, 1),
    .groups = "drop"
  )

# Tính dòng tổng cộng cho toàn bộ nhóm VMN
tong_chung <- df_vmn %>%
  summarise(
    nhom_vmn = "Tổng số ca viêm màng não",
    so_ca = n(),
    ty_le_nhom = 100.0,
    co_cn = sum(co_can_nguyen == 1),
    ty_le_co_cn = round(co_cn / so_ca * 100, 1)
  )

# 3. TÍNH CHI TIẾT TỪNG TÁC NHÂN VI SINH
tong_co_cn <- sum(df_vmn$co_can_nguyen == 1)

bang_tac_nhan <- df_vmn %>%
  filter(!is.na(tac_nhan)) %>%
  count(nhom_vmn, tac_nhan, sort = TRUE) %>%
  mutate(
    ty_le_trong_nhom_vmn = round(n / bang_nhom$so_ca[match(nhom_vmn, bang_nhom$nhom_vmn)] * 100, 1),
    ty_le_tren_tong_cn = round(n / tong_co_cn * 100, 1)
  )

# Xem kết quả và xuất Excel
print(bind_rows(tong_chung, bang_nhom))
print(bang_tac_nhan)

write_xlsx(
  list(
    "Tong_hop_nhom" = bind_rows(tong_chung, bang_nhom),
    "Chi_tiet_tac_nhan" = bang_tac_nhan
  ),
  "Ket_qua_can_nguyen_VMN.xlsx"
)