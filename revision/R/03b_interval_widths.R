#!/usr/bin/env Rscript
# Retrospective interval-width diagnostics for the two independent full-resolution
# designs. Run after script 03. Inputs are saved estimates, SEs and design summaries.
source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(`in` = file.path(revision_dir(), "inputs"), out = file.path(revision_dir(), "generated")))
rec <- read_csv_gz(file.path(opt[["in"]], "records_crossfit.csv.gz"))
arms <- read.csv(file.path(opt$out, "display1_performance.csv"))
support <- read.csv(file.path(opt[["in"]], "design", "design_support.csv"))
region <- subset(support, outcome == "correct" & K == Inf)
stopifnot(nrow(region) == 1L, region$id_width > 0,
          abs(region$id_upper - region$id_lower - region$id_width) < 1e-12)
ids <- c(ST = "cf_ST_fine", GT = "cf_GT05_fine")
keys <- c("tmle_cf", "aipw_cf", "tmle_glm")
rows <- lapply(ids, function(id) {
  d <- rec[rec$cell_id == id, ]
  stopifnot(!anyDuplicated(d$dataset), !anyDuplicated(d$seed_data))
  d[order(d$dataset), ]
})
seeds <- function(d) c(d$seed_data, d$seed_fit)
stopifnot(!length(intersect(seeds(rows$ST), seeds(rows$GT))))
B <- 20000L
seed <- 124301L
set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")

# Resample attempts, including failed fits. One index vector per design and draw
# preserves pairing across procedures. Re-estimate the common SD in each draw.
boot_coverage <- function(est, target) {
  n <- nrow(est)
  ans <- matrix(NA_real_, B, ncol(est), dimnames = list(NULL, colnames(est)))
  for (b in seq_len(B)) {
    x <- est[sample.int(n, n, replace = TRUE), , drop = FALSE]
    for (j in seq_len(ncol(x))) {
      v <- x[, j]
      v <- v[is.finite(v)]
      ans[b, j] <- mean(abs(v - target) <= Z975 * sd(v))
    }
  }
  stopifnot(all(is.finite(ans)))
  ans
}

analyse <- function(d) {
  id <- unique(d$cell_id)
  a <- arms[arms$cell_id == id, ]
  a <- a[match(keys, a$key), ]
  target <- unique(a$truth)
  stopifnot(length(id) == 1L, identical(a$key, keys), length(target) == 1L,
            abs(target - region$truth) < 1e-12, all(a$n_attempt == nrow(d)))
  e <- as.matrix(d[paste0("est_", keys)])
  s <- as.matrix(d[paste0("se_", keys)])
  colnames(e) <- colnames(s) <- keys
  # Both width choices use precisely the same estimates and denominators.
  stopifnot(identical(is.finite(e), is.finite(s)), all(s[is.finite(s)] >= 0))
  stats <- do.call(rbind, lapply(seq_along(keys), function(j) {
    ok <- is.finite(e[, j])
    x <- e[ok, j]
    w <- Z975 * s[ok, j]
    hits <- as.numeric(abs(x - target) <= w)
    emp <- mean(abs(x - target) <= Z975 * sd(x))
    stopifnot(length(x) == a$n_cov[j], abs(mean(hits) - a$coverage[j]) < 1e-12,
              abs(emp - a$cov_emp_sd[j]) < 1e-12)
    z <- (mean(x) - target) / sd(x)
    data.frame(key = keys[j], n = length(x), own = mean(hits),
               var_own = var(hits) / length(x), emp = emp,
               normal_emp = pnorm(Z975 - z) - pnorm(-Z975 - z))
  }))
  list(stats = stats, boot = boot_coverage(e, target))
}
fit <- lapply(rows, analyse)
st <- fit$ST$stats
gt <- fit$GT$stats
out <- data.frame(key = keys, n_ST = st$n, n_GT = gt$n,
                  own_ST = st$own, own_GT = gt$own, own_diff = gt$own - st$own,
                  own_mcse = sqrt(st$var_own + gt$var_own),
                  emp_ST = st$emp, emp_GT = gt$emp, emp_diff = gt$emp - st$emp,
                  emp_mcse = apply(fit$GT$boot - fit$ST$boot, 2L, sd),
                  normal_emp_ST = st$normal_emp, normal_emp_GT = gt$normal_emp,
                  bootstrap_draws = B, seed = seed)
contrasts <- read.csv(file.path(opt$out, "display1_designs.csv"))
m <- match(c("tmle", "aipw"), contrasts$key)
stopifnot(max(abs(out$own_diff[1:2] - contrasts$gt_minus_st[m])) < 1e-12,
          max(abs(out$own_mcse[1:2] - contrasts$mcse[m])) < 1e-12)
write_csv_plain(out, file.path(opt$out, "display1_widths.csv"))

# Average the empirical coverage curve exactly by integrating each interval's
# intersection with the compatible region. No target grid or normality assumption.
areas <- do.call(rbind, lapply(c("tmle_cf", "aipw_cf"), function(key) {
  x <- rows$ST[[paste0("est_", key)]]
  w <- Z975 * rows$ST[[paste0("se_", key)]]
  lo <- x - w
  hi <- x + w
  overlap <- pmax(0, pmin(hi, region$id_upper) - pmax(lo, region$id_lower))
  n_inside <- sum(lo >= region$id_lower & hi <= region$id_upper)
  stopifnot(all(is.finite(overlap)), n_inside == length(x),
            max(abs(overlap - 2*w)) < 1e-12)
  data.frame(key = key, n = length(x), n_inside = n_inside, width = region$id_width,
             mean_length = mean(2*w), mean_intersection = mean(overlap),
             uniform_coverage = mean(overlap) / region$id_width)
}))
write_csv_plain(areas, file.path(opt$out, "display1_areas.csv"))
# Two width choices for the same saved estimates. Round only for typesetting.
labels <- c("TMLE, out-of-fold SL", "AIPW, out-of-fold SL", "TMLE, logistic")
tb <- c("\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}lrrrrrr@{}}",
        "\\toprule",
        " & \\multicolumn{3}{c}{Reported SE} & \\multicolumn{3}{c}{Empirical SD} \\\\",
        "\\cmidrule(lr){2-4}\\cmidrule(l){5-7}",
        "Procedure & ST & GT & GT minus ST (MCSE) & ST & GT & GT minus ST (MCSE) \\\\",
        "\\midrule",
        sprintf("%s & %.1f & %.1f & %+.1f (%.2f) & %.1f & %.1f & %+.1f (%.2f) \\\\",
                labels, 100*out$own_ST, 100*out$own_GT, 100*out$own_diff, 100*out$own_mcse,
                100*out$emp_ST, 100*out$emp_GT, 100*out$emp_diff, 100*out$emp_mcse),
        "\\bottomrule", "\\end{tabular*}")
write_lines(tb, file.path(opt$out, "table_display1_widths.tex"))
cat("Interval diagnostics checked using", B, "bootstrap resamples per design.\n")
