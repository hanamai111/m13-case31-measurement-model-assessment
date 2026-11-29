library(haven)
library(lavaan)
library(knitr)
library(ggplot2)
library(semTools)

data_dir <- Sys.getenv("CASE31_DATA_DIR", "data")
files <- file.path(data_dir, sprintf("Case 31 Data_efcu_%s.sav", c(1, 4)))
stopifnot(all(file.exists(files)))
read_case <- function(path) read_sav(path, user_na = TRUE)
raw <- read_case(files[1])
prepared <- read_case(files[2])
employee <- paste0("q", 3:6)
operations <- c("q9_r", "q10", "q11", "q12", paste0("q", 31:34))
items <- c(employee, operations)
original_items <- c(employee, "q9", operations[-1])
stopifnot(all(original_items %in% names(raw)),
          all(c(items, "q9") %in% names(prepared)))
numeric_item <- function(x) as.numeric(zap_missing(x))
attr_text <- function(x, key) {
  a <- attr(x, key)
  paste(if (is.null(names(a))) a else paste0(a, " = ", names(a)), collapse = "; ")
}
metadata <- function(d) {
  data.frame(Variable = names(d),
             Type = sapply(d, function(x) paste(class(x), collapse = ", ")),
             Label = sapply(d, attr_text, "label"),
             Values = sapply(d, attr_text, "labels"),
             Missing_codes = sapply(d, attr_text, "na_values"),
             Missing_range = sapply(d, attr_text, "na_range"),
             row.names = NULL)
}
agreement <- c(employee, paste0("q", 31:34))
valid <- setNames(rep(list(1:5), length(items)), items)
valid[c("q10", "q11", "q12")] <- list(1:4, 1:2, 1:2)
q9 <- numeric_item(prepared$q9)
q9r <- numeric_item(prepared$q9_r)
stopifnot(all(is.na(q9) | q9 %in% 1:5),
          identical(q9r, 6 - q9))
q9_map <- data.frame(Original = 1:5, Reverse = 5:1,
                     Category = names(attr(prepared$q9, "labels")),
                     Before = as.integer(table(factor(q9, levels = 1:5))),
                     After = as.integer(table(factor(q9r, levels = 5:1))))
q9_cross <- table(Q9 = factor(q9, levels = 1:5),
                  Q9r = factor(q9r, levels = 1:5), useNA = "always")
same_raw <- sapply(original_items, function(n) {
  identical(numeric_item(raw[[n]]), numeric_item(prepared[[n]]))
})
d <- as.data.frame(lapply(prepared[items], numeric_item))
nonanswer <- sum(d$q12 == 3, na.rm = TRUE)
d$q12[d$q12 %in% 3] <- NA_real_
stopifnot(all(vapply(items, function(n) {
  all(is.na(d[[n]]) | d[[n]] %in% valid[[n]]) && sd(d[[n]], na.rm = TRUE) > 0
}, logical(1))))
cc <- d[complete.cases(d), , drop = FALSE]
desc <- do.call(rbind, lapply(items, function(n) {
  z <- na.omit(d[[n]])
  u <- (z - mean(z)) / sqrt(mean((z - mean(z))^2))
  data.frame(Item = n, Valid = length(z), Missing = sum(is.na(d[[n]])),
             Missing_pct = 100 * mean(is.na(d[[n]])), Mean = mean(z),
             SD = sd(z), Median = median(z), Min = min(z), Max = max(z),
             Codes = paste(sort(unique(z)), collapse = ", "),
             Skew = mean(u^3), Excess_kurtosis = mean(u^4) - 3,
             Low_pct = 100 * mean(z == min(valid[[n]])),
             High_pct = 100 * mean(z == max(valid[[n]])))
}))
frequencies <- do.call(rbind, lapply(items, function(n) {
  data.frame(Item = n, Code = valid[[n]],
             Count = as.integer(table(factor(d[[n]], levels = valid[[n]]))))
}))
model <- '
  Employee_Proficiencies =~ q3 + q4 + q5 + q6
  Operational_Effectiveness =~ q9_r + q10 + q11 + q12 + q31 + q32 + q33 + q34
'
fit <- cfa(model, data = cc, estimator = "ML", std.lv = TRUE)
fit_robust <- cfa(model, data = cc, estimator = "MLR", std.lv = TRUE)
constrained_model <- paste(model,
  "Employee_Proficiencies ~~ 1*Operational_Effectiveness")
fit_unity <- cfa(constrained_model, data = cc, estimator = "ML", std.lv = TRUE)
fit_keys <- c("npar", "chisq", "df", "pvalue", "cfi", "tli", "rmsea",
              "rmsea.ci.lower", "rmsea.ci.upper", "srmr")
fit_row <- function(object) {
  data.frame(N = lavInspect(object, "ntotal"),
             Converged = lavInspect(object, "converged"),
             as.list(fitMeasures(object, fit_keys)), check.names = FALSE)
}
comparison <- rbind(ML = fit_row(fit), MLR_conventional = fit_row(fit_robust),
                    Unity_boundary = fit_row(fit_unity))
robust_keys <- c("chisq.scaled", "df.scaled", "pvalue.scaled", "cfi.robust",
                 "tli.robust", "rmsea.robust", "rmsea.ci.lower.robust",
                 "rmsea.ci.upper.robust", "srmr")
robust_fit <- fitMeasures(fit_robust, robust_keys)
pe <- parameterEstimates(fit, standardized = TRUE, ci = TRUE)
st <- standardizedSolution(fit)
loading <- subset(pe, op == "=~",
                  select = c(lhs, rhs, est, se, z, pvalue, ci.lower, ci.upper, std.all))
loading$R2 <- unname(lavInspect(fit, "rsquare")[loading$rhs])
stopifnot(isTRUE(all.equal(loading$R2, loading$std.all^2)))
loading$Magnitude <- cut(abs(loading$std.all), c(0,.4,.5,.6,.7,Inf),
                         c("Very weak","Weak","Moderate","Moderate to strong","Strong"),
                         right = FALSE, include.lowest = TRUE)
corr <- subset(st, op == "~~" & lhs == "Employee_Proficiencies" &
               rhs == "Operational_Effectiveness")
checks <- function(object) {
  mat <- lavInspect(object, "cov.lv")
  est <- lavInspect(object, "est")
  p <- parameterEstimates(object)
  c(Converged = lavInspect(object, "converged"),
    Free_SE_available = all(is.finite(sqrt(diag(vcov(object))))),
    Min_residual_variance = min(diag(est$theta)),
    Min_latent_eigenvalue = min(eigen(mat, symmetric = TRUE)$values),
    Min_implied_eigenvalue = min(eigen(fitted(object)$cov, symmetric = TRUE)$values))
}
admissibility <- rbind(ML = checks(fit), MLR = checks(fit_robust),
                       Unity_boundary = checks(fit_unity))
alpha <- function(mat) {
  k <- ncol(mat)
  k / (k - 1) * (1 - sum(diag(mat)) / sum(mat))
}
rel <- function(group, object) {
  sl <- subset(standardizedSolution(object), op == "=~")
  lambda <- sl$est.std[match(group, sl$rhs)]
  theta <- 1 - lambda^2
  direction <- ifelse(group %in% c("q10","q11","q12"), -1, 1)
  z <- cc[group]
  S <- cov(z)
  R <- cor(z)
  w <- tcrossprod(direction)
  data.frame(Indicators = length(group),
             Alpha_raw_as_coded = alpha(S), Alpha_std_as_coded = alpha(R),
             Alpha_raw_keyed = alpha(S * w), Alpha_std_keyed = alpha(R * w),
             CR_as_coded = sum(lambda)^2 / (sum(lambda)^2 + sum(theta)),
             CR_keyed = sum(direction * lambda)^2 /
               (sum(direction * lambda)^2 + sum(theta)),
             AVE = mean(lambda^2), Min_loading = min(lambda),
             Max_loading = max(lambda), Abs_loading_ge_50 = sum(abs(lambda) >= .50))
}
reliability <- rbind(Employee = rel(employee, fit), Operations = rel(operations, fit))
fl <- matrix(c(sqrt(reliability$AVE[1]), corr$est.std, corr$est.std,
               sqrt(reliability$AVE[2])), 2,
             dimnames = list(rownames(reliability), rownames(reliability)))
mi <- modificationIndices(fit, sort. = TRUE)
resid_cor <- lavResiduals(fit, type = "cor.bollen")$cov
ij <- which(lower.tri(resid_cor), arr.ind = TRUE)
residuals <- data.frame(Item1 = rownames(resid_cor)[ij[,1]],
                        Item2 = colnames(resid_cor)[ij[,2]],
                        Residual = resid_cor[ij])
residuals <- residuals[order(abs(residuals$Residual), decreasing = TRUE), ]
item_dictionary <- metadata(prepared)
item_dictionary <- item_dictionary[match(items, item_dictionary$Variable), ]
item_dictionary$Values[item_dictionary$Variable == "q9_r"] <-
  paste(q9_map$Reverse, q9_map$Category, collapse = "; ")
item_dictionary$Missing_codes[item_dictionary$Variable == "q12"] <- "3 = No answer (codebook)"
if (dir.exists("results")) {
  outputs <- list("measurement-item-dictionary" = item_dictionary,
                  "reverse-coding-audit" = q9_map, "cfa-fit-summary" = comparison,
                  "standardized-loadings" = loading, "reliability-validity-summary" = reliability,
                  "indicator-descriptives" = desc, "residual-correlations" = residuals)
  for (name in names(outputs)) {
    write.csv(outputs[[name]], file.path("results", paste0(name, ".csv")))
  }
}

lecture_alpha <- compRelSEM(fit, tau.eq = TRUE, obs.var = TRUE)
lecture_cr <- compRelSEM(fit)
ave_package <- AVE(fit, obs.var = FALSE)
htmt_matrix <- htmt(model, data = cc, missing = "listwise", absolute = TRUE,
                   htmt2 = FALSE)
unity_comparison <- lavTestLRT(fit, fit_unity)
