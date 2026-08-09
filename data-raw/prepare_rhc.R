#!/usr/bin/env Rscript

if (!requireNamespace("Hmisc", quietly = TRUE)) stop("install the 'Hmisc' package first.")

vars <- c("age", "sex", "race", "edu", "income", "ninsclas", "cat1", "das2d3pc", "dnr1",
          "ca", "surv2md1", "aps1", "scoma1", "wtkilo1", "temp1", "meanbp1", "resp1",
          "hrt1", "pafi1", "paco21", "ph1", "wblc1", "hema1", "sod1", "pot1", "crea1",
          "bili1", "alb1", "resp", "card", "neuro", "gastr", "renal", "meta", "hema",
          "seps", "trauma", "ortho", "cardiohx", "chfhx", "dementhx", "psychhx",
          "chrpulhx", "renalhx", "liverhx", "gibledhx", "malighx", "immunhx", "transhx",
          "amihx")

Hmisc::getHdata(rhc)
d <- rhc[, c("swang1", "death", vars)]
d$death  <- as.integer(d$death  == "Yes")
d$swang1 <- as.integer(d$swang1 == "RHC")
for (v in vars)
  d[[v]] <- if (is.factor(d[[v]])) as.character(d[[v]]) else as.numeric(d[[v]])
d <- d[stats::complete.cases(d), ]
stopifnot(nrow(d) == 5735L)

dir.create("data", showWarnings = FALSE)
saveRDS(list(data = d, vars = vars), "data/rhc.rds")
cat("wrote data/rhc.rds:", nrow(d), "rows,", length(vars), "covariates\n")
