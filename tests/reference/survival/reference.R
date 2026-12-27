# Reference values for tests/test_survival.py, made with R survival. Run from the repository root.
suppressMessages(library(survival))
d <- read.csv("tests/reference/survival/cohort.csv", row.names = 1)
d <- d[complete.cases(d), ]
row <- function(model, term, fit, lr = NA, p = NA) {
  s <- summary(fit)
  data.frame(model = model, coef = s$coefficients[term, "coef"], lower = log(s$conf.int[term, "lower .95"]),
             upper = log(s$conf.int[term, "upper .95"]), lr_stat = lr, lr_p = p, n = s$n, events = s$nevent)
}
d$xs <- (d$x - mean(d$x)) / sd(d$x)
uni <- coxph(Surv(time, event) ~ xs + age.at.dx + strata(type), d, ties = "efron")
scale_within <- function(v) { r <- v - ave(v, d$type); r / sqrt(sum(r^2) / (length(v) - length(unique(d$type)))) }
d$xw <- scale_within(d$x); d$zw <- scale_within(d$z); d$xz <- d$xw * d$zw
m0 <- coxph(Surv(time, event) ~ xw + zw + age.at.dx + strata(type), d, ties = "efron")
m1 <- coxph(Surv(time, event) ~ xw + zw + xz + age.at.dx + strata(type), d, ties = "efron")
a <- anova(m0, m1)
out <- rbind(row("univariate_per_sd", "xs", uni), row("interaction", "xz", m1, a$Chisq[2], a[2, ncol(a)]))
out$survival_version <- as.character(packageVersion("survival"))
write.csv(out, "tests/reference/survival/reference.csv", row.names = FALSE)
print(out, digits = 10)
