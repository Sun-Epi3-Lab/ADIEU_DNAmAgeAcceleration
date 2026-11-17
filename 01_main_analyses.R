## Main manuscript analyses
## QuantiFERON Positivity is Associated with Increased Epigenetic Age Across Multiple DNA Methylation Clocks in a Cross-Sectional Study
## Input: covariates and epigenetic age estimates from GEO (GSE351885). See README.md.
## R version 4.2.2 (base R only)

options(width = 200)

# Data ----
d = read.csv(list.files(pattern = "covariates_epigenetic_age_estimates")[1])

d$qft = as.integer(d$QFT_status == "Positive")
d$female = as.integer(d$sex == "Female")
d$tb1 = log10(pmax(d$TB1_nil_adjusted_IU_mL, 0) + 0.1)
d$tb2 = log10(pmax(d$TB2_nil_adjusted_IU_mL, 0) + 0.1)
d$mitogen = d$mitogen_nil_adjusted_IU_mL

clocks = c("HorvathAA", "HannumAA", "PhenoAA", "GrimAA")

# Functions ----
fit = function(y, x, covars = "female", data = d) {
  m = lm(reformulate(c(x, covars), y), data = data)
  s = coef(summary(m))
  ci = confint(m)
  data.frame(outcome = y, exposure = x, estimate = s[x, 1], ci_low = ci[x, 1], ci_high = ci[x, 2],
             p = s[x, 4], n = nobs(m), row.names = NULL)
}

run = function(outcomes, x, covars = "female", data = d) {
  do.call(rbind, lapply(outcomes, fit, x = x, covars = covars, data = data))
}

print_table = function(x, title) {
  cat("\n", title, "\n", sep = "")
  num = sapply(x, is.numeric)
  x[num] = lapply(x[num], round, 3)
  print(x, row.names = FALSE)
}

# Participant characteristics ----
neg = d[d$qft == 0, ]
pos = d[d$qft == 1, ]

mean_row = function(v, digits = 1) {
  a = na.omit(neg[[v]])
  b = na.omit(pos[[v]])
  t = t.test(b, a)$conf.int
  f = paste0("%.", digits, "f")
  c(sprintf(paste0(f, " (", f, ")"), mean(a), sd(a)),
    sprintf(paste0(f, " (", f, ")"), mean(b), sd(b)),
    sprintf(paste0(f, " (", f, ", ", f, ")"), mean(b) - mean(a), t[1], t[2]))
}

median_row = function(v) {
  a = na.omit(neg[[v]])
  b = na.omit(pos[[v]])
  qa = quantile(a, c(0.5, 0.25, 0.75))
  qb = quantile(b, c(0.5, 0.25, 0.75))
  boot = replicate(5000, median(sample(b, replace = TRUE)) - median(sample(a, replace = TRUE)))
  ci = quantile(boot, c(0.025, 0.975))
  c(sprintf("%.2f (%.2f, %.2f)", qa[1], qa[2], qa[3]),
    sprintf("%.2f (%.2f, %.2f)", qb[1], qb[2], qb[3]),
    sprintf("%.2f (%.2f, %.2f)", median(b) - median(a), ci[1], ci[2]))
}

wilson = function(x, n) {
  z = qnorm(0.975)
  p = x / n
  centre = (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half = z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(centre - half, centre + half)
}

prop_row = function(v, level) {
  a = na.omit(neg[[v]] == level)
  b = na.omit(pos[[v]] == level)
  p0 = mean(a)
  p1 = mean(b)
  w0 = wilson(sum(a), length(a))
  w1 = wilson(sum(b), length(b))
  lo = p1 - p0 - sqrt((p1 - w1[1])^2 + (w0[2] - p0)^2)
  hi = p1 - p0 + sqrt((w1[2] - p1)^2 + (p0 - w0[1])^2)
  c(sprintf("%d (%.1f)", sum(a), 100 * p0),
    sprintf("%d (%.1f)", sum(b), 100 * p1),
    sprintf("%.1f (%.1f, %.1f)", 100 * (p1 - p0), 100 * lo, 100 * hi))
}

set.seed(2024)
characteristics = rbind(
  "N" = c(nrow(neg), nrow(pos), ""),
  "Male, n (%)" = prop_row("sex", "Male"),
  "Age, years, mean (SD)" = mean_row("age_years"),
  "Body mass index, kg/m2, mean (SD)" = mean_row("BMI_kg_m2"),
  "Never smoker, n (%)" = prop_row("smoking_status_self_reported", "Never smoker"),
  "Former smoker, n (%)" = prop_row("smoking_status_self_reported", "Former smoker"),
  "Current smoker, n (%)" = prop_row("smoking_status_self_reported", "Current smoker"),
  "TB1, IU/mL, median (IQR)" = median_row("TB1_nil_adjusted_IU_mL"),
  "TB2, IU/mL, median (IQR)" = median_row("TB2_nil_adjusted_IU_mL"),
  "Mitogen, IU/mL, median (IQR)" = median_row("mitogen_nil_adjusted_IU_mL"),
  "CD8+ T cells, mean (SD)" = mean_row("CD8T", 3),
  "CD4+ T cells, mean (SD)" = mean_row("CD4T", 3),
  "Natural killer cells, mean (SD)" = mean_row("NK", 3),
  "B cells, mean (SD)" = mean_row("Bcell", 3),
  "Monocytes, mean (SD)" = mean_row("Mono", 3),
  "Granulocytes, mean (SD)" = mean_row("Gran", 3)
)
colnames(characteristics) = c("QFT-", "QFT+", "Difference, QFT+ minus QFT- (95% CI)")
cat("\nParticipant characteristics by QFT status\n")
print(noquote(characteristics))
cat("\nMale, all participants (%):", round(100 * mean(d$sex == "Male"), 1), "\n")

set.seed(2024)
mitogen_ci = sapply(list("QFT-" = neg$mitogen, "QFT+" = pos$mitogen), function(x) {
  c(median = median(x), quantile(replicate(5000, median(sample(x, replace = TRUE))), c(0.025, 0.975)),
    below_0.5 = sum(x < 0.5))
})
cat("\nMitogen response by QFT status, median (bootstrap 95% CI) and number below 0.5 IU/mL\n")
print(round(mitogen_ci, 2))

# QFT status and EAA ----
qft = run(clocks, "qft")
qft$q = p.adjust(qft$p, "BH")
print_table(qft, "QFT+ vs QFT- difference in EAA (years), adjusted for sex")

medians = aggregate(d[clocks], list(QFT_status = d$QFT_status), median)
print_table(medians, "Median EAA (years) by QFT status")

# TB antigen responses and EAA ----
tb1 = run(clocks, "tb1")
tb1$q = p.adjust(tb1$p, "BH")
print_table(tb1, "TB1 response (per log10 unit) and EAA, adjusted for sex")

tb2 = run(clocks, "tb2")
tb2$q = p.adjust(tb2$p, "BH")
print_table(tb2, "TB2 response (per log10 unit) and EAA, adjusted for sex")

# DunedinPACE ----
pace = rbind(run("DunedinPACE", "qft", c("female", "age_years")),
             run("DunedinPACE", "tb1", c("female", "age_years")),
             run("DunedinPACE", "tb2", c("female", "age_years")))
print_table(pace, "DunedinPACE, adjusted for sex and age")

# Multivariable model ----
multivariable = run(clocks, c("tb1", "tb2", "mitogen"))
print_table(multivariable, "TB1 and TB2 (per log10 unit) and mitogen (per IU/mL) in one model, adjusted for sex")