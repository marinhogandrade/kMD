###############################################################################
## Example 2 (Section 5.2): stationarity of the signs of the daily returns.
## Two-state Markov chain, a = P(up | up) and b = P(up | down), in separate
## (not nested) sub-periods, and likelihood ratio test of equal (a, b) in all
## of them. Days with zero return are excluded, as in the paper. Each transition
## belongs to the sub-period of its second day. Since Y counts the negative
## returns before each positive one, the first day is treated as preceded by a
## positive return; the totals are then those of the paper (a = 79/169, b = 90/146).
## Base R only. Run from the repository root: Rscript examples/example2_subperiods.R
## Output: output/example2_subperiods.csv, output/example2_homogeneity.csv
###############################################################################
dir.create("output", showWarnings = FALSE)
d <- read.csv("data/USD_BRL_investing_2019-01-02_2020-03-31.csv")
d$date <- as.Date(d$date); d <- d[order(d$date), ]; d <- d[d$date <= as.Date("2020-03-27"), ]
R <- diff(d$close); day <- d$date[-1][R != 0]; up <- R[R != 0] > 0; prev <- c(TRUE, head(up, -1))
ll <- function(x, n) { p <- x / n; ifelse(x > 0, x * log(p), 0) + ifelse(x < n, (n - x) * log(1 - p), 0) }
cnt <- function(i) c(uu = sum(up[i] & prev[i]), u = sum(prev[i]), du = sum(up[i] & !prev[i]), d = sum(!prev[i]))
sub <- function(label, i) {
  k <- cnt(i); a <- k[["uu"]] / k[["u"]]; b <- k[["du"]] / k[["d"]]
  L <- 2 * (ll(k[["uu"]], k[["u"]]) + ll(k[["du"]], k[["d"]]) - ll(k[["uu"]] + k[["du"]], k[["u"]] + k[["d"]]))
  data.frame(period = label, days = sum(i), up_up = k[["uu"]], from_up = k[["u"]], a = a, down_up = k[["du"]], from_down = k[["d"]], b = b,
             diff = b - a, se_diff = sqrt(a * (1 - a) / k[["u"]] + b * (1 - b) / k[["d"]]), Lambda = L, p_unadjusted = pchisq(L, 1, lower.tail = FALSE))
}
hom <- function(label, g) {
  K <- sapply(split(seq_along(up), g), cnt); T <- rowSums(K); m <- ncol(K)
  La <- 2 * (sum(ll(K["uu", ], K["u", ])) - ll(T["uu"], T["u"])); Lb <- 2 * (sum(ll(K["du", ], K["d", ])) - ll(T["du"], T["d"]))
  L <- La + Lb; df <- 2 * (m - 1)
  set.seed(1); Bm <- 100000                     # check of the chi-square approximation: a, b fixed at the pooled estimates
  sim <- function(n, p) { X <- sapply(n, function(q) rbinom(Bm, q, p)); N <- matrix(n, Bm, m, byrow = TRUE)
    2 * (rowSums(ll(X, N)) - ll(rowSums(X), sum(n))) }
  S <- sim(K["u", ], T["uu"] / T["u"]) + sim(K["d", ], T["du"] / T["d"])
  data.frame(partition = label, LR_a = La, LR_b = Lb, LR = L, df = df, p_value = pchisq(L, df, lower.tail = FALSE), p_simulated = mean(S >= L - 1e-9), row.names = NULL)
}
y20 <- day >= as.Date("2020-01-01"); h2 <- day >= as.Date("2019-07-01") & !y20
res <- rbind(sub("whole period", rep(TRUE, length(up))), sub("2019, January to June", !h2 & !y20), sub("2019, July to December", h2),
             sub("2020, January to March 27", y20), sub("2019", !y20))
g3 <- ifelse(y20, 3, ifelse(h2, 2, 1))
H <- rbind(hom("three sub-periods", g3), hom("2019 and 2020", y20))
options(width = 200); print(res, digits = 3, row.names = FALSE); print(H, digits = 3, row.names = FALSE)
write.csv(res, file.path("output", "example2_subperiods.csv"), row.names = FALSE)
write.csv(H, file.path("output", "example2_homogeneity.csv"), row.names = FALSE)
