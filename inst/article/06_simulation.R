## Step 6. Monte Carlo study with known groups of records.
## Records are drawn from C0 latent groups whose subspaces are rotations of a
## common one; amplitudes vary across records and across beats. Every
## operator of the article is fitted on training records and evaluated on
## new records from the same groups. Writes the replicates (sim_reps.csv),
## the summary by cell (sim_summary.csv) and the values quoted in the text
## (values_sim.tex).

source(file.path(Sys.getenv("BP_ARTICLE", system.file("article", package = "beatpool")), "helpers.R"))
suppressPackageStartupMessages(library(parallel))

NREP <- as.integer(Sys.getenv("BP_SIM_REPS", "100"))
P <- 40L          # samples per beat
R0 <- 6L          # dimension of each group subspace
NB <- 150L        # beats per record
HTEST <- 30L      # new records per replicate
K <- 3L           # decoding dimension, k
EPS <- 0.1        # within-group rotation
SIGMA <- 0.08     # isotropic noise
AMP_REC <- 0.5    # sd of log amplitude across records
AMP_BEAT <- 0.3   # sd of log amplitude across beats of a record
MARGIN <- 0.01    # rule for the number of bases, as in Step 5
SPECTRUM <- exp(-(seq_len(R0) - 1) / 2)

## q = 4 truncates the moments below the dimension of the group subspaces,
## q = 10 keeps them nearly whole.
CELLS <- rbind(
  expand.grid(C0 = 1L, delta = 0, H = c(30L, 90L), q = c(4L, 10L)),
  expand.grid(C0 = 3L, delta = c(0.1, 0.2, 0.4), H = c(30L, 90L), q = c(4L, 10L)))
CELLS$cell <- seq_len(nrow(CELLS))

skew <- function(p) {
  O <- matrix(stats::rnorm(p * p), p, p)
  (O - t(O)) / sqrt(2 * p)
}

## Records of the groups g, with the group bases Qg.
draw_records <- function(g, Qg) {
  lapply(g, function(j) {
    s <- simulate_beats(H = 1L, n = NB, p = P, q = R0, model = "heterogeneous",
                        epsilon = EPS, basis = Qg[[j]], sigma = SIGMA,
                        spectrum = SPECTRUM)
    X <- s$X[[1]] * exp(stats::rnorm(1L, 0, AMP_REC))
    X * exp(stats::rnorm(NB, 0, AMP_BEAT))
  })
}

## Adjusted Rand index of two partitions.
ari <- function(a, b) {
  tab <- table(a, b)
  ch <- function(x) sum(x * (x - 1) / 2)
  n <- sum(tab)
  e <- ch(rowSums(tab)) * ch(colSums(tab)) / (n * (n - 1) / 2)
  m <- (ch(rowSums(tab)) + ch(colSums(tab))) / 2
  if (m == e) return(1)
  (ch(tab) - e) / (m - e)
}

one_rep <- function(cell, rep) {
  set.seed(100000L * cell$cell + rep)
  QMAX <- cell$q
  Q0 <- orthonormalize(dhmt_basis(P)[, seq_len(R0)], R0)
  Qg <- lapply(seq_len(cell$C0), function(j)
    if (cell$C0 == 1L) Q0 else orthonormalize(beatpool:::.expm(cell$delta * skew(P)) %*% Q0, R0))
  g_tr <- rep_len(seq_len(cell$C0), cell$H)
  g_te <- rep_len(seq_len(cell$C0), HTEST)
  Xtr <- draw_records(g_tr, Qg)
  Xte <- draw_records(g_te, Qg)

  st <- lapply(Xtr, record_stats, q = QMAX)
  mom <- lapply(st, `[[`, "moment")
  bases <- lapply(Xtr, pca_basis, q = QMAX)
  nb <- vapply(Xtr, nrow, integer(1))
  cvC <- cv_shared(mom, k = K, C = 1:6, starts = 3L, margin = MARGIN)
  Cc <- attr(cvC, "choice")
  fit3 <- pool_shared(mom, k = K, C = 3L, starts = 10L)
  fitc <- if (Cc == 1L) NULL else pool_shared(mom, k = K, C = Cc, starts = 10L)
  P1 <- list(
    covn = orthonormalize(pool_covariance(Xtr, q = QMAX, weights = nb)$T, K),
    spec = orthonormalize(pool_spectral(bases, q = QMAX)$T, K),
    enorm = leading(Reduce(`+`, lapply(st, `[[`, "M")), K))

  te <- lapply(Xte, record_stats, q = QMAX)
  err <- function(Bs) mean(vapply(te, function(z)
    min(vapply(Bs, function(B) beat_error(z$Xc, z$dn, B), numeric(1))), numeric(1)))
  local <- mean(vapply(seq_along(Xte), function(h)
    beat_error(te[[h]]$Xc, te[[h]]$dn, orthonormalize(pca_basis(Xte[[h]], q = QMAX)$T, K)),
    numeric(1)))
  ## the error predicted at the receiver from the moments: the upper bound of
  ## Proposition 4, averaged over the new records, for the chosen bases
  Bc <- if (is.null(fitc)) list(P1$enorm) else fitc$T
  bound <- mean(vapply(te, function(z) {
    kept <- vapply(Bc, function(B) sum(diag(crossprod(B, z$M %*% B))), numeric(1))
    1 - max(kept)
  }, numeric(1)))

  data.frame(cell = cell$cell, C0 = cell$C0, delta = cell$delta, H = cell$H, q = QMAX, rep = rep,
             covn = err(list(P1$covn)), spec = err(list(P1$spec)),
             enorm = err(list(P1$enorm)), multi3 = err(fit3$T), cvC = err(Bc),
             local = local, bound = bound, chosenC = Cc,
             ari3 = if (cell$C0 > 1L) ari(fit3$group, g_tr) else NA_real_,
             aric = if (cell$C0 > 1L && Cc > 1L) ari(fitc$group, g_tr) else NA_real_)
}

## BP_SIM_REUSE=1 rebuilds the summary, values and table from the stored
## replicates instead of simulating again.
if (Sys.getenv("BP_SIM_REUSE") == "1" && file.exists(out("sim_reps.csv"))) {
  reps <- utils::read.csv(out("sim_reps.csv"))
  NREP <- max(reps$rep)
} else {
  jobs <- expand.grid(cell = CELLS$cell, rep = seq_len(NREP))
  res <- mclapply(seq_len(nrow(jobs)), function(i)
    one_rep(CELLS[jobs$cell[i], ], jobs$rep[i]), mc.cores = cores)
  bad <- vapply(res, inherits, logical(1), "try-error")
  if (any(bad)) stop("failed replicates: ", sum(bad))
  reps <- do.call(rbind, res)
  utils::write.csv(reps, out("sim_reps.csv"), row.names = FALSE)
}

## Summary by cell: means with Monte Carlo standard errors, differences
## against one assembled moment and the frequency of each chosen C.
summ <- do.call(rbind, lapply(split(reps, reps$cell), function(d) {
  mse <- function(x) c(mean(x), stats::sd(x) / sqrt(length(x)))
  data.frame(cell = d$cell[1], C0 = d$C0[1], delta = d$delta[1], H = d$H[1], q = d$q[1], n = nrow(d),
             covn = mean(d$covn), spec = mean(d$spec), enorm = mean(d$enorm),
             multi3 = mean(d$multi3), cvC = mean(d$cvC), local = mean(d$local),
             bound = mean(d$bound),
             d_enorm_spec = mse(d$enorm - d$spec)[1], se_enorm_spec = mse(d$enorm - d$spec)[2],
             d_multi3_enorm = mse(d$multi3 - d$enorm)[1], se_multi3_enorm = mse(d$multi3 - d$enorm)[2],
             d_cvC_enorm = mse(d$cvC - d$enorm)[1], se_cvC_enorm = mse(d$cvC - d$enorm)[2],
             d_cvC_multi3 = mse(d$cvC - d$multi3)[1], se_cvC_multi3 = mse(d$cvC - d$multi3)[2],
             p_true = mean(d$chosenC == d$C0[1]), p_C1 = mean(d$chosenC == 1L),
             p_C3 = mean(d$chosenC == 3L), mean_C = mean(d$chosenC),
             ari3 = mean(d$ari3), aric = mean(d$aric, na.rm = TRUE),
             gap_bound = mean(d$bound - d$cvC))
}))
utils::write.csv(summ, out("sim_summary.csv"), row.names = FALSE)

## Values for the text, one key per quantity and cell label.
lab <- function(r) sprintf("c%d:d%02d:H%d:q%d", r$C0, round(100 * r$delta), r$H, r$q)
f3 <- function(x) formatC(x, format = "f", digits = 3)
f2 <- function(x) formatC(x, format = "f", digits = 2)
f4 <- function(x) formatC(x, format = "f", digits = 4)
## differences in the text: math minus sign, no negative zero, as in values.tex
fd <- function(x) { x <- round(x, 3); x[x == 0] <- 0; sprintf("$%.3f$", x) }
keys <- c(sprintf("\\bpval{sim:reps}{%d}", NREP),
          sprintf("\\bpval{sim:p}{%d}", P), sprintf("\\bpval{sim:r}{%d}", R0),
          sprintf("\\bpval{sim:n}{%d}", NB), sprintf("\\bpval{sim:htest}{%d}", HTEST),
          sprintf("\\bpval{sim:k}{%d}", K),
          sprintf("\\bpval{sim:eps}{%s}", EPS), sprintf("\\bpval{sim:sigma}{%s}", SIGMA),
          sprintf("\\bpval{sim:amprec}{%s}", AMP_REC), sprintf("\\bpval{sim:ampbeat}{%s}", AMP_BEAT))
for (i in seq_len(nrow(summ))) {
  r <- summ[i, ]; l <- lab(r)
  keys <- c(keys,
    sprintf("\\bpval{sim:%s:ptrue}{%s}", l, f2(r$p_true)),
    sprintf("\\bpval{sim:%s:meanC}{%s}", l, f2(r$mean_C)),
    sprintf("\\bpval{sim:%s:d:enorm:spec}{%s}", l, fd(r$d_enorm_spec)),
    sprintf("\\bpval{sim:%s:se:enorm:spec}{%s}", l, fd(r$se_enorm_spec)),
    sprintf("\\bpval{sim:%s:d:multi3:enorm}{%s}", l, fd(r$d_multi3_enorm)),
    sprintf("\\bpval{sim:%s:se:multi3:enorm}{%s}", l, fd(r$se_multi3_enorm)),
    sprintf("\\bpval{sim:%s:d:cvC:enorm}{%s}", l, fd(r$d_cvC_enorm)),
    sprintf("\\bpval{sim:%s:d:cvC:multi3}{%s}", l, fd(r$d_cvC_multi3)),
    sprintf("\\bpval{sim:%s:se:cvC:multi3}{%s}", l, fd(r$se_cvC_multi3)),
    sprintf("\\bpval{sim:%s:gap}{%s}", l, f4(r$gap_bound)))
  if (r$C0 > 1L) keys <- c(keys, sprintf("\\bpval{sim:%s:ari3}{%s}", l, f2(r$ari3)))
}
writeLines(keys, out("values_sim.tex"))

## Table for the article.
fmt <- function(x) f3(x)
ord <- order(summ$C0, summ$delta, summ$H, summ$q)
rows <- vapply(ord, function(i) {
  r <- summ[i, ]
  sprintf("%d & %s & %d & %d & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\",
          r$C0, if (r$C0 == 1L) "--" else f2(r$delta), r$H, r$q, fmt(r$covn), fmt(r$spec),
          fmt(r$enorm), fmt(r$multi3), fmt(r$cvC), fmt(r$local), f2(r$p_true),
          f2(r$mean_C), if (r$C0 > 1L) f2(r$ari3) else "--")
}, character(1))
writeLines(c("\\begin{tabular}{rrrrrrrrrrrrr}", "\\toprule",
             "$C_0$ & $\\delta$ & $H$ & $q$ & Global & Moment & Normalized & Three & Chosen & Local & Correct $C$ & Mean $C$ & ARI \\\\",
             "\\midrule", rows, "\\bottomrule", "\\end{tabular}"),
           out("tab_sim.tex"))
message("simulation: ", nrow(reps), " replicates")
