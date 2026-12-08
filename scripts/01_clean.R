# liệt kê biến
  names(vmn_clean_01)
# cài package
  install.packages("tidyverse")
  library(dplyr) # để dùng mutate
  library(ggplot2)
  library(tidyr)
# phân loại biến
  m <- vmn_clean_01
  factor_vars <- c("gioitinh", "daudau", "bssot", "nhinmo", "soanhsang", "giamthinhluc", "aogiac", "nonoi",
                  "bsrlyt", "anuongkem", "yeuco", "cogiat", "tieukotuchu", "nhindoi", "bitieu", "dtd",
                  "cushing", "stroke", "tcvmn", "viemxoang", "ptxoang", "ptsonao", "hiv", "ungthu",
                  "coguong", "kernig", "brudzinski", "liet12", "liet2duoi", "lietvannhan","caubangquang",
                  "lietmat", "maudnt", "kqvmn", "bienchung")
  keep_chr_vars <- c("snv")
  m <- m %>%
    mutate(
      across(any_of(factor_vars), as.factor),
      across(
        -any_of(c(factor_vars, keep_chr_vars)),
        as.numeric
      )
    )
# kiểm tra có trùng biến định danh snv
  m$snv <- trimws(m$snv)
  sum(duplicated(m$snv))
# kiểm tra biến factor nào còn NA
  colSums(is.na(m[factor_vars]))
# kiểm tra maudnt
  m %>%
    filter(is.na(maudnt)) %>%
    select(snv, maudnt, bcdnt,neudnt,kqvmn)
  
  m <- m %>%
    filter(snv != "24-0094271") # xóa do kiểm tra chạm mạch ko có kết quả TB DNT
  
# chuyển NA thành 0
  vars_na_0 <- c("bsrlyt", "anuongkem", "yeuco", "cogiat",
                 "tieukotuchu", "nhindoi", "bitieu", "lietmat")
  
  m[vars_na_0] <- lapply(m[vars_na_0], function(x) {
    x <- as.character(x)
    x[is.na(x)] <- "0"
    factor(x)
  })
  
# lỗi lầm biến ngaynv
  m$ngaynv <- as.Date(as.character(vmn_clean_01$ngaynv),
                      format = "%Y-%m-%d")
  m$nam <- as.numeric(format(m$ngaynv, "%Y"))
  m$tuoi <- m$nam - m$namsinh
  head(m[, c("ngaynv", "nam", "namsinh", "tuoi")]) # kiểm tra tương ứng chưa
# kiểm tra NA trong biến numeric
  m %>% # nếu lỗi thiếu lib, chạy lại dplyr
    summarise(across(everything(), ~sum(is.na(.)))) %>%
    print(width = Inf)
  
  na_check <- m %>%
    summarise(across(everything(), ~sum(is.na(.)))) %>%
    tidyr::pivot_longer(
      cols = everything(),
      names_to = "ten_bien",
      values_to = "so_NA"
    )
  na_check %>%
    filter(so_NA > 0)
  
  m %>%
    filter(is.na(ure)) %>%
    select(snv, ure) %>%
    print(n = Inf)
  
  m %>%
    filter(is.na(cre)) %>%
    select(snv, cre) %>%
    print(n = Inf)
  # bổ sung dữ liệu thiếu cre
  m <- m %>%
    mutate(cre = case_when(
      snv == "25-0057205" ~ 0.69,
      TRUE ~ cre
    ))
  # eGFR
  m %>%
    filter(is.na(egfr)) %>%
    select(snv, egfr)
  m <- m %>%
    mutate(egfr = case_when(
      snv == "25-0057205" ~ 113.9,
      TRUE ~ egfr
    ))
  # bcdnt
  m %>%
    filter(is.na(bcdnt)) %>%
    select(snv, bcdnt, neudnt, lymdnt, eosdnt)
  
  m <- m %>%
    mutate(
      bcdnt  = if_else(snv == "23-0091271", 2, bcdnt),
      neudnt = if_else(snv == "23-0091271", 0, neudnt),
      lymdnt = if_else(snv == "23-0091271", 100, lymdnt),
      eosdnt = if_else(snv == "23-0091271", 0, eosdnt)
    )
  # kiểm tra lại sau sửa
  m %>%
    filter(snv == "23-0091271") %>%
    select(snv, bcdnt, neudnt, lymdnt, eosdnt)
  # tiếp tục sửa
  m <- m %>%
    mutate(bcdnt = case_when(
      snv == "23-0036174" ~ 1164,
      snv == "23-0020310" ~ 56,
      snv == "23-0105835" ~ 19,
      TRUE ~ bcdnt
    ))
# tìm lỗi neu + lym + eos > 100
  m %>%
    filter(neudnt + lymdnt + eosdnt > 100) %>%
    select(snv, bcdnt, neudnt, lymdnt, eosdnt) %>%
    print(n = Inf)
# sửa hàng "25-0026920"
  m %>%
    filter(snv == "25-0026920") %>%
    select(snv, bcdnt, neudnt, lymdnt, eosdnt, gludnt, glutm, prodnt, cldnt, lacdnt, bidnt)
  m <- m %>%
    mutate(
      neudnt = if_else(snv == "25-0026920", 50, neudnt),
      gludnt = if_else(snv == "25-0026920", 2.98, gludnt),
      eosdnt = if_else(snv == "25-0026920", 0, eosdnt)
    )
# sửa hàng "25-0030375"
  m %>%
    filter(snv == "25-0030375") %>%
    select(snv, bcdnt, neudnt, lymdnt, eosdnt, gludnt, glutm, prodnt, cldnt, lacdnt, bidnt)
  m <- m %>%
    mutate(
      neudnt = if_else(snv == "25-0030375", 30, neudnt),
      lymdnt = if_else(snv == "25-0030375", 60.5, lymdnt),
      gludnt = if_else(snv == "25-0030375", 3.43, gludnt),
      eosdnt = if_else(snv == "25-0030375", 0.7, eosdnt),
      bcdnt = ifelse(snv == "25-0030375", 147, bcdnt)
    )
# sửa hàng 25-0116196
  m %>%
    filter(snv == "25-0116196") %>%
    select(snv, bcdnt, neudnt, lymdnt, eosdnt, gludnt, glutm, prodnt, cldnt, lacdnt, bidnt)
  m <- m %>%
    mutate(
      eosdnt = ifelse(snv == "25-0116196", 0.4, eosdnt)
    )
# lacdnt == 0
  m %>%
    filter(lacdnt == 0) %>%
    select(snv, bcdnt, neudnt, lymdnt, eosdnt, gludnt, glutm, prodnt, cldnt, lacdnt, bidnt)  
  
  m <- m %>%
    mutate(across(
      c(lacdnt, bidnt, cldnt),
      ~ na_if(., 0)
    ))
# lọc điều kiện kqvmn
  m %>%
    filter(kqvmn == 1, bcdnt < 5) %>%
    select(snv, kqvmn, bcdnt, neudnt, lymdnt, eosdnt, prodnt, gludnt) %>%
    print(n = Inf)
  
  m <- m %>%
    mutate(
      kqvmn = as.character(kqvmn),
      kqvmn = if_else(
        snv %in% c("25-0080395", "25-0046961",
                   "25-0057648", "24-0054626") & kqvmn == "1",
        "0",
        kqvmn
      ),
      kqvmn = factor(kqvmn)
    )
# kiểm tra outlier
  m %>%
   filter(spo2 < 80) %>%
   select(snv,spo2) %>%
    print(n = Inf)
  
  m <- m %>%
    mutate(
      cc = ifelse(snv == "25-0020633", 162, cc),
      cn = ifelse(snv == "25-0092748", 66, cn),
      cn = ifelse(snv == "24-0083275", 48, cn),
      cn = ifelse(snv == "25-0115710", 54, cn),
      cn = ifelse(snv == "24-0076286", 52, cn),
      cn = ifelse(snv == "24-0124024", 50, cn)
    )
  
  m <- m %>%
    mutate(
      tst = ifelse(snv == "23-0019082", 90, tst),
      hatr = ifelse(snv == "25-0053570", 60, hatr),
      hatr = ifelse(snv == "25-0120576", 70, hatr),
      tem = ifelse(snv == "25-0003778", 36, tem),
      tem = ifelse(snv == "25-0101187", 36, tem),
      tem = ifelse(snv == "23-0110420", 37.8, tem),
      tem = ifelse(snv == "23-0056028", 37, tem),
      rr = ifelse(snv == "23-0098559", 18, rr),
      rr = ifelse(snv == "24-0120202", 18, rr),
      rr = ifelse(snv == "24-0115979", 18, rr),
      rr = ifelse(snv == "23-0031306", 18, rr),
      rr = ifelse(snv == "25-0037690", 20, rr),
      spo2 = ifelse(snv == "24-0062514", 95, spo2),
      spo2 = ifelse(snv == "25-0117709", 90, spo2),
      spo2 = ifelse(snv == "23-0023865", 95, spo2),
      spo2 = ifelse(snv == "23-0075599", 92, spo2),
      spo2 = ifelse(snv == "23-0045446", 98, spo2)
    )
 
  m <- m %>%
  mutate(
    tem = if_else(
      snv %in% c("25-0027742", "25-0010418", "25-0024956",
                 "25-0016421", "25-0090538", "25-0092582",
                 "23-0057045"),
      tem / 10,
      tem
    ))
# kiểm tra biến
  summary (m$gcs)
  summary (m$wbc)
    boxplot(m$wbc,
            main = "Boxplot WBC",
            ylab = "WBC",
            col = "blue")
    boxplot.stats(m$wbc)$out
    m %>%
      filter(wbc %in% boxplot.stats(m$wbc)$out) %>%
      select(snv, wbc)
  
  summary (m$neu)
    boxplot(m$neu,
            main = "Boxplot Neu",
            ylab = "Neu",
            col = "blue")
    boxplot.stats(m$neu)$out
    m %>%
      filter(neu %in% boxplot.stats(m$neu)$out|
             neu >= wbc) %>%
      select(snv, neu, wbc) %>%
      print(n = Inf)
    
  summary (m$lym)
    boxplot(m$lym,
            main = "Boxplot Lym",
            ylab = "Lym",
            col = "blue")
    boxplot.stats(m$lym)$out
    m %>%
      filter(lym %in% boxplot.stats(m$lym)$out|
               lym >= wbc) %>%
      select(snv, lym, wbc) %>%
      print(n = Inf)  
    
  summary(m$eos)
    boxplot(m$eos,
            main = "Boxplot Eos",
            ylab = "Eos",
            col = "blue")
    boxplot.stats(m$eos)$out
    m %>%
      filter(eos %in% boxplot.stats(m$eos)$out |
               eos >= wbc) %>%
      select(snv, eos, wbc) %>%
      print(n = Inf)
    
    m %>%
      filter(eos + neu + lym > wbc) %>%
      select(snv, neu, lym, eos, wbc) %>%
      print(n = Inf)
    
    m <- m %>%
      mutate(
        lym = ifelse(snv == "24-0086447", 1.04, lym),
        wbc = ifelse(snv == "25-0041367", 6.38, wbc),
        eos = ifelse(snv == "25-0041367", 0.02, eos),
        neu = ifelse(snv == "25-0058978", 8.8, neu),
        lym = ifelse(snv == "25-0058978", 0.434, lym),
        neu = ifelse(snv == "25-0096150", 4.46, neu),
        neu = ifelse(snv == "25-0092748", 5.01, neu),
        lym = ifelse(snv == "25-0092748", 0.922, lym),
        neu = ifelse(snv == "24-0076286", 7.6, neu),
        neu = ifelse(snv == "24-0111050", 8.51, neu),
        eos = ifelse(snv == "25-0012405", 0.06, eos),
        lym = ifelse(snv == "25-0047703", 1.5, lym),
        lym = ifelse(snv == "25-0041369", 1.84, lym),
        lym = ifelse(snv == "24-0039190", 1.2, lym),
        lym = ifelse(snv == "24-0094203", 2.14, lym),
        eos = ifelse(snv == "25-0010418", 0.11, eos),
        eos = ifelse(snv == "25-0033829", 0.088, eos),
        eos = ifelse(snv == "25-0027890", 0, eos),
        eos = ifelse(snv == "24-0076608", 0.33, eos),
        eos = ifelse(snv == "24-0051352", 0.119, eos),
        eos = ifelse(snv == "24-0055075", 0.111, eos),
        eos = ifelse(snv == "24-0122002", 0.112, eos),
        eos = ifelse(snv == "24-0100354", 0.7, eos),
        eos = ifelse(snv == "23-0049164", 0.157, eos),
        eos = ifelse(snv == "24-0050728", 0.179, eos),
        eos = ifelse(snv == "24-0081325", 0.03, eos),
        eos = ifelse(snv == "24-0084335", 0.06, eos),
        neu = ifelse(snv == "24-0004530", 6.67, neu),
        lym = ifelse(snv == "24-0093344", 1.95, lym),
        eos = ifelse(snv == "24-0100247", 0.27, eos),
      )
  summary(m$hb)
  summary(m$plt)
    boxplot.stats(m$hb)$out
    boxplot.stats(m$plt)$out
    m %>%
      filter(hb %in% boxplot.stats(m$hb)$out|
            plt %in% boxplot.stats(m$plt)$out) %>%
      select(snv, hb, plt) %>%
      print(n = Inf)
    
  summary(m$ure)  
  summary(m$cre)
  boxplot.stats(m$ure)$out
  boxplot.stats(m$cre)$out
  m %>%
    filter(ure %in% boxplot.stats(m$ure)$out|
          cre %in% boxplot.stats(m$cre)$out) %>%
    select(snv, ure, cre) %>%
    print(n = Inf)
  m <- m %>%
    mutate(
      ure = ifelse(snv == "25-0126593", NA, ure),
      ure = ifelse(snv == "25-0005654", 22.7, ure),
      ure = ifelse(snv == "24-0113628 ", 25.2, ure),
      cre = ifelse(snv == "24-0103879", 1.24, cre),
      cre = ifelse(snv == "24-0073860", 0.52, cre),
      cre = ifelse(snv == "24-0004530", 0.85, cre),
      cre = ifelse(snv == "23-0082382", 1.07, cre),
      cre = ifelse(snv == "24-0026777", 0.88, cre),
    )
  
  summary(m$egfr)
  m %>%
   filter(egfr > 130) %>%
   select(snv, cre, egfr)
  m <- m %>%
    mutate(
      egfr = ifelse(snv == "24-0088486", 31, egfr))
# bil toàn phần
  summary(m$bitp)
  summary(m$bitt)
  m <- m %>%
    mutate(
      across(c(bitp, bitt), ~ na_if(., 0))
    )
  m %>%
    filter(bitp == 0|
             bitt == 0|
             bitp <= bitt) %>%
    select(snv, bitp, bitt) %>%
    print(n = Inf)
  
  m <- m %>%
    mutate(
      across(
        bitp,
        ~ if_else(
          snv %in% c(
            "25-0012405", "25-0044586", "24-0014372",
            "24-0003323", "24-0012879", "24-0069201",
            "24-0122002", "24-0013130", "24-0024519",
            "24-0000779", "23-0118288"),
          .x *17.1,
          .x ))) # đổi đơn vị
  summary(m$ast)
  summary(m$alt)
  m %>%
    filter(ast == 0|alt ==0) %>%
    select(snv, ast, alt) %>%
    print(n = Inf)
  m <- m %>%
    mutate(
      ast = ifelse(snv == "25-0057205", 30, ast),
      alt = ifelse(snv == "25-0057205", 16.3, alt)) #xem CLS trước nhập viện
  
  summary(m$na)
  summary(m$ka)
  summary(m$cl)
  m %>%
    filter(na < 90|na >= 170| ka < 2| ka > 6| cl < 70| cl > 125) %>%
    select(snv, na, ka, cl) %>%
    print(n = Inf)
  m <- m %>%
    mutate(
      cl = ifelse(snv == "25-0090538", 103, cl),
      ka = ifelse(snv == "25-0049219", 3.24, ka),
      ka = ifelse(snv == "25-0041369", 3.99, ka),
      cl = ifelse(snv == "24-0076608", 99, cl),
      na = ifelse(snv == "24-0052836", 137, na),
      na = ifelse(snv == "24-0071691", 128, na),
      na = ifelse(snv == "24-0047181", 144, na),
      cl = ifelse(snv == "24-0101948", 101, cl),
      cl = ifelse(snv == "23-0025132", 98, cl)
      ) # kiểm tra data, type nhầm
  
  summary(m$crp)
  summary(m$pct)
  m <- m %>%
    mutate(
      across(c(crp, pct), ~ na_if(., 0))
    )
  summary(m$glutm)
  summary(m$gludnt)
  m %>%
    filter(glutm < 3 | glutm > 25 | gludnt < 1 | gludnt > 10 | glutm <= gludnt) %>%
    select(snv, glutm, gludnt) %>%
    print(n = Inf)
  summary(m$maudnt)
  m %>%
    filter(!maudnt %in% 1:5) %>%
    select(snv, maudnt) %>%
    print(n = Inf)
  m <- m %>%
    mutate(
      maudnt = case_when(
        snv %in% c(
          "24-0047181", "24-0100814", "24-0122000",
          "23-0032600", "23-0012291", "23-0022628",
          "24-0001869", "23-0058807", "23-0051516",
          "23-0056028", "23-0104262", "25-0117709",
          "23-0005086", "23-0089977"
        ) ~ "5",
        snv == "23-0014488" ~ "1",
        TRUE ~ as.character(maudnt)
      )
    )
  m <- m %>%
    mutate(
      maudnt = factor(maudnt, levels = 1:5)
    )
  
summary(m$hcdnt)
m %>%
  filter(hcdnt > 8000) %>%
  select(snv, hcdnt) %>%
  print(n = Inf)

summary(m$bcdnt)
m %>%
  filter(bcdnt == 0 & (neudnt + lymdnt + eosdnt > 0)) %>%
  select(snv, bcdnt, neudnt, lymdnt, eosdnt) %>%
  print(n = Inf)
m %>%
  filter(bcdnt > 10000) %>%
  select(snv, bcdnt, neudnt, lymdnt, eosdnt) %>%
  print(n = Inf)

summary(m$prodnt)
  m %>%
    filter(prodnt == 0 | prodnt > 1000) %>%
    select(snv, prodnt) %>%
    print(n = Inf)
summary(m$lacdnt)
summary(m$bidnt)
summary(m$cldnt)
  m %>%
    filter(lacdnt > 20 | bidnt > 8 | cldnt <100) %>%
    select(snv, lacdnt, bidnt, cldnt) %>%
    print(n = Inf)
  
summary(m$kqvmn)
summary(m$bienchung)
  m %>%
    filter(bienchung == 1) %>%
    select(snv, bienchung) %>%
    print(n = Inf)
  
  m <- m %>%
    mutate(
      glutm = case_when(
        snv == "25-0108426" ~ 8.6,
        snv == "25-0025800" ~ 14.6,
        snv == "25-0127474" ~ 10.5,
        snv == "25-0033829" ~ 18.4,
        snv == "25-0014979" ~ 9.8,
        snv == "25-0017343" ~ 5.2,
        snv == "25-0109552" ~ 4.5,
        snv == "24-0017583" ~ 6.7,
        snv == "24-0052593" ~ 7.1,
        snv == "24-0037407" ~ 8.1,
        snv == "24-0033110" ~ 6.7,
        snv == "24-0119449" ~ 6.9,
        snv == "24-0114386" ~ 7,
        snv == "24-0055090" ~ 5.7,
        snv == "24-0035336" ~ 19.4,
        snv == "24-0100814" ~ 6.7,
        snv == "24-0073860" ~ 7,
        snv == "24-0096724" ~ 5.5,
        snv == "24-0094202" ~ 20.2,
        snv == "24-0103336" ~ 6.5,
        snv == "24-0126207" ~ 6.9,
        snv == "23-0026570" ~ 20.9,
        snv == "23-0089423" ~ 17.9,
        snv == "23-0083551" ~ 7.3,
        snv == "23-0113352" ~ 10,
        snv == "23-0118288" ~ 16.4,
        snv == "23-0023865" ~ 12.9,
        snv == "23-0101516" ~ 9.3,
        snv == "23-0106768" ~ 5,
        snv == "25-0036430" ~ 14.5,
        TRUE ~ as.numeric(glutm)
      ),
      gludnt = case_when(
        snv == "25-0094612" ~ 1.24,
        snv == "24-0038126" ~ 4.6,
        snv == "24-0070504" ~ 3.89,
        snv == "24-0072324" ~ 3.51,
        snv == "24-0093344" ~ 2.67,
        snv == "24-0054626" ~ 3.27,
        snv == "24-0051120" ~ 4.98,
        snv == "23-0115418" ~ 6.09,
        snv == "23-0065893" ~ 4.22,
        snv == "24-0113628" ~ 3.8,
        TRUE ~ as.numeric(gludnt)
      ),
      cldnt = case_when(
        snv == "25-0049219" ~ 127.7,
        snv == "24-0061520" ~ NA,
        snv == "24-0103879" ~ 116.4,
        snv == "24-0069201" ~ 123.7,
        TRUE ~ as.numeric(cldnt)
      ),
      lacdnt = case_when(
        snv == "24-0016351" ~ 3.76,
        snv == "24-0120336" ~ 2.61,
        TRUE ~ as.numeric(lacdnt)
      )
    )
  
  m %>%
    filter(glutm <= gludnt) %>%
    select(snv, glutm, gludnt) %>%
    print(n = Inf)
# tinh gọn bộ số
  rm("m$ngaynv","m$nam","m$namsinh")
