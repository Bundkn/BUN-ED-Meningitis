library(readxl)
library(dplyr)

m$snv <- trimws(as.character(m$snv))
bosung$snv <- trimws(as.character(bosung$snv))

# Kiểm tra cấu trúc
names(bosung)
# Kiểm tra trùng snv trong m
dup_m <- m %>%
  count(snv) %>%
  filter(n > 1)

# Kiểm tra trùng snv trong Excel
dup_bosung <- bosung %>%
  count(snv) %>%
  filter(n > 1)

dup_m
dup_bosung
# Có trong m nhưng không có trong Excel
snv_thieu_excel <- anti_join(m, bosung, by = "snv")

# Có trong Excel nhưng không có trong m
snv_thieu_m <- anti_join(bosung, m, by = "snv")

# Số lượng
nrow(snv_thieu_excel)
nrow(snv_thieu_m)
# Tạo bảng đối chiếu những bệnh nhân có mặt ở cả hai bộ dữ liệu
ss_kqvmn <- m %>%
  select(snv, kqvmn_m = kqvmn) %>%
  inner_join(
    bosung %>% select(snv, kqvmn_excel = kqvmn),
    by = "snv"
  ) %>%
  mutate(
    kqvmn_m = suppressWarnings(as.numeric(as.character(kqvmn_m))),
    kqvmn_excel = suppressWarnings(as.numeric(as.character(kqvmn_excel)))
  )

# Tìm các trường hợp kqvmn sai lệch
kqvmn_sailech <- ss_kqvmn %>%
  filter(
    coalesce(kqvmn_m != kqvmn_excel, FALSE) |
      xor(is.na(kqvmn_m), is.na(kqvmn_excel))
  )

# Xem kết quả
kqvmn_sailech

# Số trường hợp sai lệch
nrow(kqvmn_sailech)
# Kiểm tra trên dữ liệu Excel
kiemtra_vmn <- bosung %>%
  mutate(
    kqvmn_num = suppressWarnings(as.numeric(as.character(kqvmn))),
    vmn_num = suppressWarnings(as.numeric(as.character(vmn)))
  )

# kqvmn = 1 nhưng vmn thiếu
loi_vmn_1 <- kiemtra_vmn %>%
  filter(kqvmn_num == 1 & is.na(vmn_num))

# kqvmn = 0 nhưng vmn có giá trị
loi_vmn_0 <- kiemtra_vmn %>%
  filter(kqvmn_num == 0 & !is.na(vmn_num))

loi_vmn_1
loi_vmn_0

# Số lượng sai lệch
nrow(loi_vmn_1)
nrow(loi_vmn_0)
# Các biến cần bổ sung
bien_moi <- c(
  "vmn", "vkdnt", "laodnt",
  "namdnt", "virusdnt", "aidnt"
)

# Kiểm tra biến mới có bị trùng tên trong m không
stopifnot(!any(bien_moi %in% names(m)))

# Kiểm tra tính duy nhất của snv trước khi ghép
stopifnot(nrow(dup_m) == 0, nrow(dup_bosung) == 0)

# Bổ sung dữ liệu
m <- m %>%
  left_join(
    bosung %>% select(snv, all_of(bien_moi)),
    by = "snv"
  )
# Tạo biến loaivmn
m <- m %>%
  mutate(
    kqvmn_num = as.numeric(as.character(kqvmn)),
    vmn_num = as.numeric(as.character(vmn)),
    
    loaivmn = case_when(
      kqvmn_num == 0 & is.na(vmn_num) ~ 0,
      kqvmn_num == 1 & vmn_num %in% c(1, 2) ~ 1,
      kqvmn_num == 1 & vmn_num %in% c(3, 4, 5) ~ 2,
      TRUE ~ NA_real_
    )
  ) %>%
  mutate(
    loaivmn = factor(
      loaivmn,
      levels = c(0, 1, 2)
    )
  ) %>%
  select(-kqvmn_num, -vmn_num)
# Phân bố kết cục mới
table(m$loaivmn, useNA = "always")

# Đối chiếu chéo với kqvmn và vmn
table(
  m$kqvmn,
  m$loaivmn,
  useNA = "always"
)

# Kiểm tra số lượng NA của các biến mới
m %>%
  summarise(
    across(
      all_of(c(bien_moi, "loaivmn")),
      ~ sum(is.na(.))
    )
  )

# chuyển factor
m <- m %>%
  mutate(
    across(
      c(kqvmn, vmn, vkdnt, laodnt, namdnt, virusdnt, aidnt),
      as.factor
    )
  )
# Kiểm tra cấu trúc
str(m[, c("snv", "kqvmn", bien_moi, "loaivmn")])