# Changelog

## beatpool 0.3.1

- New article step `06_simulation.R`: a Monte Carlo study with known
  groups of records (separation, number of records and truncation of the
  transmitted moments), writing `sim_reps.csv`, `sim_summary.csv`,
  `values_sim.tex` and `tab_sim.tex`.

- New article step `07_lowcomplexity.R` (exploratory): shared bases
  rounded to entries in {0, ±1} or {0, ±1/2, ±1}, with the scale chosen
  by the receiver from the moments alone, writing `lowcomplexity.csv`,
  `values_lc.tex` and `tab_lowcomplexity.tex`. It reuses the seeds of
  step 2, so its exact bases match the published ones.

- A test of
  [`pool_shared()`](https://raydonal.github.io/beatpool/reference/pool_shared.md)
  compared a subspace distance with zero to within 1e-8, which rounding
  exceeded on some BLAS builds; the tolerance is now 1e-6.

- `run_all.R` runs both new steps. No function of the package changes,
  and the results of steps 1 to 5 are unchanged.

## beatpool 0.3.0

- In the table and figure of bit rates written by the article scripts,
  local PCA is labelled “Local PCA, basis sent”: there it pays for its
  basis and is no longer an oracle. No number changes.

- New
  [`cv_shared()`](https://raydonal.github.io/beatpool/reference/cv_shared.md):
  the receiver chooses the number of shared bases by leave-one-group-out
  cross-validation on the transmitted moments alone. Since each
  normalised beat has unit norm, `tr(R_h) = 1`, and the error of any
  basis on a record is known to within the tail `1 - sum(values)` of its
  moment.

- [`pool_shared()`](https://raydonal.github.io/beatpool/reference/pool_shared.md)
  computes the scores of all records in one matrix product and keeps a
  record in its group when that group ties for the best, so that no
  assignment recurs. The fitted bases and groups of the article are
  unchanged.

- New article step `05_choose_C.R` (exploratory): nested evaluation of
  the choice of the number of shared bases at the receiver.

- The article scripts write the table of held-out errors at k = 3 and k
  = 10, and the share of the distance between moment pooling and local
  PCA closed by three shared bases (`gap:` keys of `values.tex`).

- [`simulate_beats()`](https://raydonal.github.io/beatpool/reference/simulate_beats.md)
  labels every beat `"normal"` (with `normal = TRUE`) in the homogeneous
  and heterogeneous models, which have a single class; they were `NA`.
  The simulated signals are unchanged.

- Raydonal Ospina is now the sole author and copyright holder; Abel
  Borges is acknowledged in the README.

- The package now reproduces every table, figure and number of the
  accompanying article: the scripts in
  `system.file("article", package = "beatpool")` download the data and
  run the analysis (see the vignette “Reproducing the article”).

- New
  [`download_physionet()`](https://raydonal.github.io/beatpool/reference/download_physionet.md)
  downloads a PhysioNet database, and
  [`read_database()`](https://raydonal.github.io/beatpool/reference/read_database.md)
  reads every record of a WFDB database into beat matrices with the
  settings of the article.

- New attention over transmitted moments.
  [`attention_weights()`](https://raydonal.github.io/beatpool/reference/attention_weights.md)
  and
  [`pool_attention()`](https://raydonal.github.io/beatpool/reference/pool_attention.md)
  score each transmitted moment against a query moment of the beats to
  be compressed and pool the moments with softmax weights; equal weights
  are the limit of infinite temperature. Options: symmetric projection
  and cosine scores, sparsemax weights, a sink key holding the mean
  moment, a subtracted mean moment (differential attention),
  interpolation with the query moment, several heads and sparse weights.

- New
  [`select_attention()`](https://raydonal.github.io/beatpool/reference/select_attention.md)
  and
  [`select_tau()`](https://raydonal.github.io/beatpool/reference/select_tau.md):
  settings chosen by leave-one-out over the transmitted moments,
  optionally with queries of the size that a new record will have.

- New
  [`refine_moments()`](https://raydonal.github.io/beatpool/reference/refine_moments.md):
  self-attention among records with a symmetric, doubly stochastic
  matrix found by Sinkhorn iterations; it leaves the mean moment
  unchanged.

- New
  [`stream_attention()`](https://raydonal.github.io/beatpool/reference/stream_attention.md):
  one basis per block of beats, with the moment of the earlier beats as
  query.

## beatpool 0.2.0

- New
  [`energy_moment()`](https://raydonal.github.io/beatpool/reference/energy_moment.md)
  and
  [`pool_energy()`](https://raydonal.github.io/beatpool/reference/pool_energy.md):
  moments of beats normalised by their energy, optimal for the mean
  per-beat relative error.
- New
  [`pool_shared()`](https://raydonal.github.io/beatpool/reference/pool_shared.md)
  and
  [`select_shared()`](https://raydonal.github.io/beatpool/reference/select_shared.md):
  several shared bases fitted from the moments already transmitted by
  the records.

## beatpool 0.1.0

- First version: moment pooling, direction pooling, hierarchical
  pooling, residual imputation, metrics, simulation and a WFDB reader in
  R.
