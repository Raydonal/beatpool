## Step 7 (exploratory). Multiplication-free versions of the shared bases.
## Each basis B (p x k) is rounded to T = round(m a B) / m, clipped to [-1, 1],
## so that its entries lie in {0, +-1} (m = 1) or {0, +-1/2, +-1} (m = 2) and
## the coefficients T' x need only additions and shifts at the recorder. The
## decoder projects on the span of T. The receiver picks the scale a from the
## training moments alone, maximizing the sum of tr(P_T M_h): the bound of
## Proposition 4 holds for the projector on any k-dimensional subspace, so the
## receiver can also predict the error of the rounded bases on a new record.
## Writes lowcomplexity.csv, values_lc.tex and tab_lowcomplexity.tex.

source(file.path(Sys.getenv("BP_ARTICLE", system.file("article", package = "beatpool")), "helpers.R"))
suppressPackageStartupMessages(library(parallel))

K <- 3L; QMAX <- 10L
AGRID <- seq(0.5, 8, by = 0.25)
NBOOT <- 2000L

proj <- function(T) {
  T <- T[, colSums(abs(T)) > 0, drop = FALSE]
  if (!ncol(T)) return(NULL)
  d <- qr(T)
  qr.Q(d)[, seq_len(d$rank), drop = FALSE]
}
round_basis <- function(B, a, m) pmin(pmax(round(m * a * B) / m, -1), 1)
kept <- function(U, M) if (is.null(U)) 0 else sum(diag(crossprod(U, M %*% U)))
choose_a <- function(B, Ms, m) {
  v <- vapply(AGRID, function(a) {
    U <- proj(round_basis(B, a, m))
    if (is.null(U) || ncol(U) < ncol(B)) return(-Inf)
    sum(vapply(Ms, function(M) kept(U, M), numeric(1)))
  }, numeric(1))
  AGRID[which.max(v)]
}

run <- function(t) {
  X <- readRDS(out(sprintf("beats_%s.rds", t)))
  group <- if (t == "incart") vapply(X, attr, "", "patient") else names(X)
  st <- lapply(X, record_stats, q = QMAX)
  folds <- unique(group)
  res <- mclapply(seq_along(folds), function(fi) {
    held <- which(group == folds[fi]); tr <- setdiff(seq_along(X), held)
    Ms <- lapply(st[tr], `[[`, "M")
    sets <- list(one = list(leading(Reduce(`+`, Ms), K)),
                 three = pool_shared(lapply(st[tr], `[[`, "moment"), k = K, C = 3L,
                                     seed = 1000L * fi + 10L * K + 3L)$T)  # as in Step 2
    ## the same fit from another set of random starts, to measure the
    ## dependence of Algorithm 1 on its starting assignments
    alt <- pool_shared(lapply(st[tr], `[[`, "moment"), k = K, C = 3L, seed = 1000L * fi + 7L)$T
    do.call(rbind, lapply(names(sets), function(s) {
      Bs <- sets[[s]]
      Ts <- lapply(1:2, function(m) Map(function(B) round_basis(B, choose_a(B, Ms, m), m), Bs))
      Us <- lapply(Ts, function(L) lapply(L, proj))
      do.call(rbind, lapply(held, function(h) {
        z <- st[[h]]
        e <- function(L) min(vapply(L, function(U) beat_error(z$Xc, z$dn, U), numeric(1)))
        b <- function(L) 1 - max(vapply(L, function(U) kept(U, z$M), numeric(1)))
        nz <- function(L) mean(vapply(L, function(T) sum(T != 0) - ncol(T), numeric(1)))
        data.frame(corpus = t, group = group[h], record = names(X)[h], set = s,
                   exact = e(Bs), exact_alt = if (s == "three") e(alt) else NA_real_,
                   r1 = e(Us[[1]]), r2 = e(Us[[2]]),
                   bound_r1 = b(Us[[1]]), bound_r2 = b(Us[[2]]),
                   adds_r1 = nz(Ts[[1]]), adds_r2 = nz(Ts[[2]]), mults = nrow(Bs[[1]]) * K)
      }))
    }))
  }, mc.cores = cores)
  do.call(rbind, res)
}

r <- do.call(rbind, lapply(c("mitbih", "svdb", "incart"), run))
utils::write.csv(r, out("lowcomplexity.csv"), row.names = FALSE)

## Means over groups and paired bootstrap intervals over groups.
by_group <- function(d, v) tapply(d[[v]], d$group, mean)
boot_ci <- function(x, seed) {
  set.seed(seed)
  b <- replicate(NBOOT, mean(sample(x, replace = TRUE)))
  c(mean(x), stats::quantile(b, c(0.025, 0.975), names = FALSE))
}
f3 <- function(x) formatC(x, format = "f", digits = 3)
## intervals in the text, formatted as in values.tex (math minus, no negative zero)
z3 <- function(x) { x <- round(x, 3); x[x == 0] <- 0; x }
ci <- function(v) sprintf("$%.3f$ [$%.3f$, $%.3f$]", z3(v[1]), z3(v[2]), z3(v[3]))
keys <- c(sprintf("\\bpval{lc:k}{%d}", K))
rows <- character(0)
gaps <- numeric(0)
names_c <- c(mitbih = "MIT-BIH", svdb = "SVDB", incart = "INCART")
for (t in names(names_c)) for (s in c("one", "three")) {
  d <- r[r$corpus == t & r$set == s, ]
  g <- lapply(c("exact", "r1", "r2", "bound_r1", "bound_r2"), by_group, d = d)
  names(g) <- c("exact", "r1", "r2", "bound_r1", "bound_r2")
  sd <- 10L * match(t, names(names_c)) + match(s, c("one", "three"))
  d1 <- boot_ci(g$r1 - g$exact, sd); d2 <- boot_ci(g$r2 - g$exact, sd + 100L)
  gap2 <- mean(abs(g$bound_r2 - g$r2))
  gaps <- c(gaps, gap2, mean(abs(g$bound_r1 - g$r1)))
  l <- sprintf("%s:%s", t, s)
  keys <- c(keys,
    sprintf("\\bpval{lc:%s:exact}{%s}", l, f3(mean(g$exact))),
    sprintf("\\bpval{lc:%s:r1}{%s}", l, f3(mean(g$r1))),
    sprintf("\\bpval{lc:%s:r2}{%s}", l, f3(mean(g$r2))),
    sprintf("\\bpval{lc:%s:d1}{%s}", l, ci(d1)),
    sprintf("\\bpval{lc:%s:d2}{%s}", l, ci(d2)),
    sprintf("\\bpval{lc:%s:gap2}{%s}", l, f3(gap2)),
    sprintf("\\bpval{lc:%s:adds2}{%.0f}", l, mean(d$adds_r2)),
    sprintf("\\bpval{lc:%s:mults}{%d}", l, d$mults[1]))
  rows <- c(rows, sprintf("%s & %s & %s & %s & %s & %s & %.0f & %.0f & %d \\\\",
    if (s == "one") names_c[[t]] else "", if (s == "one") "1" else "3",
    f3(mean(g$exact)), f3(mean(g$r1)), f3(mean(g$r2)), f3(mean(g$bound_r2)),
    mean(d$adds_r1), mean(d$adds_r2), d$mults[1]))
}
## rounded three bases against one exact basis
for (t in names(names_c)) {
  e1 <- by_group(r[r$corpus == t & r$set == "one", ], "exact")
  r3 <- by_group(r[r$corpus == t & r$set == "three", ], "r2")
  keys <- c(keys, sprintf("\\bpval{lc:%s:r2three:exactone}{%s}", t,
                          ci(boot_ci(r3[names(e1)] - e1, 500L + match(t, names(names_c))))))
}
keys <- c(keys, sprintf("\\bpval{lc:gapmax}{%s}", f3(max(gaps))))
for (t in names(names_c)) {
  d <- r[r$corpus == t & r$set == "three", ]
  keys <- c(keys, sprintf("\\bpval{lc:%s:starts}{%s}", t,
                          ci(boot_ci(by_group(d, "exact_alt") - by_group(d, "exact"),
                                     700L + match(t, names(names_c))))))
}
writeLines(keys, out("values_lc.tex"))
writeLines(c("\\begin{tabular}{llrrrrrrr}", "\\toprule",
             "& $C$ & Exact & $\\{0,\\pm1\\}$ & $\\{0,\\pm\\frac12,\\pm1\\}$ & Predicted & Additions & Additions & Products \\\\",
             "& & & & & & $\\{0,\\pm1\\}$ & $\\{0,\\pm\\frac12,\\pm1\\}$ & exact \\\\",
             "\\midrule", rows, "\\bottomrule", "\\end{tabular}"),
           out("tab_lowcomplexity.tex"))
message("low-complexity bases: ", nrow(r), " rows")
