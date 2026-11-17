## Supplementary analyses
## QuantiFERON Positivity is Associated with Increased Epigenetic Age Across Multiple DNA Methylation Clocks in a Cross-Sectional Study
## Input: covariates, epigenetic age estimates, and processed beta matrix from GEO (GSE351885). See README.md.
## R version 4.2.2 (base R; the clock CpG coverage analysis also needs the methylCIPHER package)

options(width = 200)

# Data ----
d = read.csv(list.files(pattern = "covariates_epigenetic_age_estimates")[1])

d$qft = as.integer(d$QFT_status == "Positive")
d$female = as.integer(d$sex == "Female")
d$tb1 = log10(pmax(d$TB1_nil_adjusted_IU_mL, 0) + 0.1)
d$tb2 = log10(pmax(d$TB2_nil_adjusted_IU_mL, 0) + 0.1)
d$mitogen = d$mitogen_nil_adjusted_IU_mL
d$smoking = match(d$smoking_status_self_reported, c("Never smoker", "Former smoker", "Current smoker")) - 1

clocks = c("HorvathAA", "HannumAA", "PhenoAA", "GrimAA")
pc_clocks = c("PCHorvathAA", "PCHannumAA", "PCPhenoAA", "PCGrimAA")
cells = c("CD8T", "CD4T", "NK", "Bcell", "Mono")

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

run_all = function(outcomes, covars = "female", data = d, x = c("qft", "tb1", "tb2")) {
  do.call(rbind, lapply(x, run, outcomes = outcomes, covars = covars, data = data))
}

print_table = function(x, title) {
  cat("\n", title, "\n", sep = "")
  num = sapply(x, is.numeric)
  x[num] = lapply(x[num], round, 3)
  print(x, row.names = FALSE)
}

# Clock CpG coverage on EPIC v2 ----
beta_file = list.files(pattern = "processed_beta_matrix")[1]
n_columns = length(scan(beta_file, what = "", sep = "\t", nlines = 1, quiet = TRUE))
measured = read.delim(beta_file, colClasses = c("character", rep("NULL", n_columns - 1)))[[1]]

cpgs = function(file, object = file) {
  e = new.env()
  data(list = file, package = "methylCIPHER", envir = e)
  get(object, envir = e)
}

clock_cpgs = list(
  HorvathAA = cpgs("Horvath1_CpGs")$CpGmarker,
  HannumAA = cpgs("Hannum_CpGs")$Marker,
  PhenoAA = cpgs("PhenoAge_CpGs")$CpG,
  GrimAA = cpgs("CalcGrimAgeV1", "CpGs_GrimAge1"),
  PC_clocks = cpgs("PCClocks_CpGs"),
  DunedinPACE = cpgs("DunedinPACE_CpGs")
)

coverage = data.frame(clock = names(clock_cpgs),
                      clock_cpgs = lengths(clock_cpgs),
                      measured = sapply(clock_cpgs, function(x) sum(x %in% measured)))
coverage$absent = coverage$clock_cpgs - coverage$measured
coverage$percent_measured = 100 * coverage$measured / coverage$clock_cpgs
print_table(coverage, "Clock CpGs measured on EPIC v2")

# Mitogen response ----
print_table(run(clocks, "mitogen"), "Mitogen response (per IU/mL) and EAA, adjusted for sex")

# Extreme values removed ----
d_extreme = d
for (cl in clocks) {
  z = (d[[cl]] - mean(d[[cl]], na.rm = TRUE)) / sd(d[[cl]], na.rm = TRUE)
  d_extreme[[cl]][abs(z) >= 4] = NA
}
cat("\nObservations removed (at least 4 SD from the clock mean)\n")
print(sapply(clocks, function(cl) sum(is.na(d_extreme[[cl]])) - sum(is.na(d[[cl]]))))

print_table(run_all(clocks, data = d_extreme), "EAA after removing extreme values, adjusted for sex")

# BMI and smoking ----
print_table(run(clocks, "qft", c("female", "BMI_kg_m2", "smoking")),
            "QFT+ vs QFT- difference in EAA (years), adjusted for sex, BMI, and smoking (0 = never, 1 = former, 2 = current)")

# QFT+ participants only ----
print_table(run_all(clocks, data = d[d$qft == 1, ], x = c("tb1", "tb2")),
            "TB1 and TB2 (per log10 unit) and EAA in QFT+ participants, adjusted for sex")

# TB antigen responses adjusted for QFT status ----
print_table(run_all(clocks, c("female", "qft"), x = c("tb1", "tb2")),
            "TB1 and TB2 (per log10 unit) and EAA, adjusted for sex and QFT status")

# Alternative transformations of TB antigen responses ----
transformations = list(
  "log10(x + 0.1)" = function(x) log10(x + 0.1),
  "log10(x + 0.01)" = function(x) log10(x + 0.01),
  "log10(x + 1)" = function(x) log10(x + 1),
  "asinh(x)" = function(x) asinh(x),
  "untransformed" = function(x) x
)
transformed = NULL
for (antigen in c("TB1", "TB2")) {
  for (tf in names(transformations)) {
    d_tf = d
    d_tf$x = as.numeric(scale(transformations[[tf]](pmax(d[[paste0(antigen, "_nil_adjusted_IU_mL")]], 0))))
    r = run(clocks, "x", data = d_tf)
    r$exposure = paste0(antigen, ", ", tf)
    transformed = rbind(transformed, r)
  }
}
print_table(transformed, "EAA per SD of the transformed TB antigen response, adjusted for sex")

# Cell type proportions ----
cell_adjusted = run_all(clocks, c("female", cells))
cell_adjusted$estimate_sex_only = run_all(clocks)$estimate
cell_adjusted$percent_change = 100 * (cell_adjusted$estimate - cell_adjusted$estimate_sex_only) / cell_adjusted$estimate_sex_only
print_table(cell_adjusted, "EAA adjusted for sex and cell type proportions (granulocytes = reference)")

print_table(run_all("DunedinPACE", c("female", "age_years", cells)),
            "DunedinPACE, adjusted for sex, age, and cell type proportions")

# PC clocks ----
pc = rbind(cbind(adjustment = "sex", run_all(pc_clocks)),
           cbind(adjustment = "sex + cell types", run_all(pc_clocks, c("female", cells))))
print_table(pc, "PC clocks, adjusted for sex, with and without cell type proportions")

# GrimAge2 components ----
components = c("DNAm_ADM", "DNAm_B2M", "DNAm_CystatinC", "DNAm_GDF15", "DNAm_Leptin",
               "DNAm_PAI1", "DNAm_TIMP1", "DNAm_PackYears", "DNAm_logCRP", "DNAm_logHbA1c")
d_g2 = d
d_g2[components] = lapply(d[components], function(x) as.numeric(scale(x)))

print_table(run_all(components, c("female", "age_years"), data = d_g2),
            "GrimAge2 components (SD units), adjusted for sex and age")