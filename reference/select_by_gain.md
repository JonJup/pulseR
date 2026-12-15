# Choose the number of local types by share of BIC gain

Picks, for each region, the smallest number of local types whose
weighted BIC reaches a share \`tau\` of that region's total BIC gain.
Use it when the BIC curve rises steeply, then flattens, and the maximum
sits far out on the plateau.

## Usage

``` r
select_by_gain(x, tau = 0.9)

# S3 method for class 'pulse_gain_selection'
print(x, ...)
```

## Arguments

- x:

  A `"pulse_local_types"` object from
  [`get_local_types`](https://jonjup.github.io/pulseR/reference/get_local_types.md),
  or a numeric G x region matrix of weighted BIC whose row names are the
  candidate G values.

- tau:

  Single number in \\(0, 1\]\\. Share of the total BIC gain the selected
  G must reach. Default 0.9. `tau = 1` reproduces maximum BIC.

- ...:

  Unused.

## Value

A list of class `"pulse_gain_selection"` with one selected G per region,
named by region. Pass it unchanged as `n_local_types` to
[`get_local_types`](https://jonjup.github.io/pulseR/reference/get_local_types.md);
each length-1 element fixes that region's G. Attributes: `gain`, the G x
region matrix of shares \\s_r(G)\\ (`NA` where a candidate was not
fitted), and `tau`. Use `unlist(G)` for a plain integer vector.

## Details

For region \\r\\ with fitted candidates \\G_1 \< \dots \< G_m\\, the
gain share of \\G\\ is \$\$s_r(G) = \frac{\mathrm{BIC}\_r(G) -
\mathrm{BIC}\_r(G_1)} {\max_G \mathrm{BIC}\_r(G) -
\mathrm{BIC}\_r(G_1)},\$\$ and the selected count is the smallest \\G\\
with \\s_r(G) \ge \tau\\. \\\mathrm{BIC}\_r(G)\\ is the best value over
covariance models at that \\G\\, i.e. the curve shown by
`plot_local_types(x, what = "bic")`.

**Why maximum BIC overshoots.** With many units, the penalty \\p \log
n\_{\mathrm{eff}}\\ is small compared with the likelihood gained by
adding components that bend around non-Gaussian cluster shapes.
Spatially autocorrelated units make this worse, because
\\n\_{\mathrm{eff}} = \sum_i w\_{ir}\\ overstates the independent
information. Maximum BIC then estimates the density well but lands on
the plateau, which is not the same as finding a useful number of types.

**Why a share.** Because \\s_r\\ is scale-free, one `tau` applies to
every region, even when BIC ranges differ by orders of magnitude between
regions.

**Baseline.** The baseline is the smallest fitted \\G\\ of each region.
Scan from `n_local_types = 1`: if any region's smallest fitted \\G\\ is
above 1, shares are measured from different baselines and a warning is
given. A flat curve (no gain at all) selects the smallest fitted \\G\\.

**What this rule is not.** It is a parsimony heuristic, like a
share-of-variance elbow rule. It has no probabilistic interpretation,
and `tau` is a judgement call. Report the `tau` you used and check
sensitivity, at least `tau = 0.9` against `0.95`: a step in the BIC
curve can make the selected \\G\\ jump.

**Using the result.** This function only selects; it does not refit.
Pass the result as `n_local_types` in a second call to
[`get_local_types`](https://jonjup.github.io/pulseR/reference/get_local_types.md)
with all other arguments unchanged. The initialization and EM are
deterministic, so the refit reproduces the scan's fit at that \\G\\,
with the covariance model still chosen by weighted BIC.

## See also

[`get_local_types`](https://jonjup.github.io/pulseR/reference/get_local_types.md),
[`plot_local_types`](https://jonjup.github.io/pulseR/reference/plot_local_types.md)
with `what = "bic"`.

## Examples

``` r
set.seed(1)
n <- 200
env <- data.frame(ID = seq_len(n),
                  temp     = stats::rnorm(n),
                  slope    = stats::rnorm(n),
                  rainfall = stats::rnorm(n))
W <- matrix(stats::runif(n * 2), ncol = 2)
W <- W / rowSums(W)
lt <- get_local_types(env, regions = W, units = env$ID,
                      n_local_types = 1:4)
G <- select_by_gain(lt, tau = 0.9)
G
#> Local types by BIC gain share (tau = 0.9):
#> Region1 Region2 
#>       1       1 
#> Pass as `n_local_types =` to get_local_types().
attr(G, "gain")
#>   Region1 Region2
#> 1       1       1
#> 2       1       1
#> 3       1       1
#> 4       1       1
lt2 <- get_local_types(env, regions = W, units = env$ID,
                       n_local_types = G)
```
