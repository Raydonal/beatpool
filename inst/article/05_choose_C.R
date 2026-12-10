## Step 5. Choice of the number of shared bases C at the receiver.
## Within each held-out fold of step 2, the receiver chooses C in 1..6 by
## leave-one-group-out cross-validation on the training moments alone
## (cv_shared): the smallest C whose cross-validated error is within 0.01,
## the margin of the study, of the lowest. It then fits that many bases, and
## the held-out record uses the best of them on its beats. Also records the held-out error of every C, and the
## choice the receiver would make with all records of the corpus.
## This analysis was added after the INCART database had been read; it is
## exploratory and the article reports it as such.

source(file.path(Sys.getenv("BP_ARTICLE", system.file("article", package = "beatpool")), "helpers.R"))
suppressPackageStartupMessages(library(parallel))

QMAX <- 10L
KK <- c(3L, 10L)
CS <- 1:6
MARGIN <- 0.01

run_corpus <- function(t) {
  X <- readRDS(out(sprintf("beats_%s.rds", t)))
  group <- if (t == "incart") vapply(X, attr, "", "patient") else names(X)
  records <- names(X)
  H <- length(X)
  folds <- unique(group)
  st <- lapply(X, record_stats, q = QMAX)
  mom <- lapply(st, `[[`, "moment")

  one_fold <- function(fi) {
    held <- which(group == folds[fi])
    tr <- setdiff(seq_len(H), held)
    res <- list(); cvs <- list()
    for (k in KK) {
      cv <- cv_shared(mom[tr], k = k, C = CS, groups = group[tr], margin = MARGIN, seed = 7000L + 100L * fi + k)
      cvs[[length(cvs) + 1L]] <- data.frame(corpus = CORPORA[[t]], fold = folds[fi], k = k,
                                            C = cv$C, cv = cv$cv, chosen = attr(cv, "choice"))
      Bs <- lapply(CS, function(C)
        if (C == 1L) list(leading(Reduce(`+`, lapply(st[tr], `[[`, "M")), k))
        else pool_shared(mom[tr], k = k, C = C, seed = 1000L * fi + 10L * k + C)$T)
      for (h in held) {
        z <- st[[h]]
        e <- vapply(Bs, function(b) beat_error(z$Xc, z$dn, b[[choose_basis(b, z$Xc, z$dn)]]),
                    numeric(1))
        res[[length(res) + 1L]] <- data.frame(
          corpus = CORPORA[[t]], record = records[h], k = k,
          method = c(paste0("multi", CS), "cvC"), C = c(CS, attr(cv, "choice")),
          beat = c(e, e[attr(cv, "choice")]))
      }
    }
    list(res = do.call(rbind, res), cv = do.call(rbind, cvs))
  }

  t0 <- Sys.time()
  z <- mclapply(seq_along(folds), one_fold, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(z, inherits, logical(1), "try-error")
  if (any(bad)) stop(as.character(z[[which(bad)[1]]]))
  message(CORPORA[[t]], " done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
  write.csv(do.call(rbind, lapply(z, `[[`, "res")), out(sprintf("%s_cvheld.csv", t)), row.names = FALSE)
  write.csv(do.call(rbind, lapply(z, `[[`, "cv")), out(sprintf("%s_cvfold.csv", t)), row.names = FALSE)

  ## the choice with every record of the corpus, as a receiver would make it
  all <- do.call(rbind, lapply(KK, function(k) {
    cv <- cv_shared(mom, k = k, C = CS, groups = group, margin = MARGIN, seed = 9000L + k)
    data.frame(corpus = CORPORA[[t]], k = k, C = cv$C, cv = cv$cv, tail = cv$tail,
               chosen = attr(cv, "choice"))
  }))
  write.csv(all, out(sprintf("%s_cvall.csv", t)), row.names = FALSE)
}

for (t in names(CORPORA)) run_corpus(t)
