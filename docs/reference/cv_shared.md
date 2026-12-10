# Choose the number of shared bases at the receiver

Leave-one-group-out cross-validation of the number of shared bases from
the transmitted moments alone. Each normalised beat has unit norm, so
\\(tr(R\_h) = 1\\) and, for any basis \\(B\\), \\(1 - tr(B^T M\_h B) -
\\rho\_h \\le E\_h(B) \\le 1 - tr(B^T M\_h B)\\), where \\(\\rho\_h = 1
- tr(\\Gamma\_h)\\) is the tail the receiver can compute. The function
leaves out each group of records in turn, fits `C` bases on the others,
gives each left-out record the basis that retains most of its moment and
averages the upper bound \\(1 - tr(B^T M\_h B)\\), first within groups
and then over groups. No beat leaves its record.

## Usage

``` r
cv_shared(
  moments,
  k,
  C = 1:6,
  groups = NULL,
  starts = 10L,
  iters = 50L,
  margin = 0,
  seed = NULL
)
```

## Arguments

  - moments:
    
    A list of `bp_moment` objects.

  - k:
    
    Dimension of each basis.

  - C:
    
    Candidate numbers of shared bases. `C = 1` is energy-normalised
    pooling.

  - groups:
    
    Optional grouping of the records (for example patients); one group
    is left out at a time. Defaults to one group per record.

  - starts, iters:
    
    Passed to the fitting algorithm of \[pool\_shared()\].

  - margin:
    
    The choice is the smallest `C` whose cross-validated error is within
    `margin` of the lowest.

  - seed:
    
    Optional seed. The random state of the session is restored.

## Value

A data frame with the candidate `C`, the cross-validated upper bound
`cv` on the mean per-beat error and the mean tail `tail`, with the
chosen value in the attribute `choice`.

## Examples

``` r
sim <- simulate_beats(H = 8, n = 50, p = 20, q = 3, seed = 3)
m <- lapply(sim$X, energy_moment, q = 5)
cv_shared(m, k = 2, C = 1:3, starts = 2, seed = 1)
#>   C        cv      tail
#> 1 1 0.4923590 0.2336241
#> 2 2 0.4926150 0.2336241
#> 3 3 0.4931131 0.2336241
```
