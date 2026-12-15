# Mosaic types from co-occurrence signatures

Clusters polygons by their signatures and selects the number of mosaic
types.

## Usage

``` r
# S3 method for class 'pulse_dmm'
print(x, ...)

get_mosaic_types(
  signatures,
  n_mosaic_types = 2:10,
  method = c("dmm", "pam"),
  distance = c("js", "hellinger", "tv", "bray", "euclidean"),
  crisp = FALSE,
  metric = c("borda", "CH_JS", "R2_JS", "GD5", "FS", "stability", "silhouette_fuzzy",
    "silhouette", "ICL", "BIC"),
  fuzziness = 2,
  stability_B = 10L,
  sample_size = 5000,
  dmm_control = list(),
  seed = NULL,
  verbose = TRUE,
  configuration = NULL
)

# S3 method for class 'pulse_mosaic_types'
print(x, ...)
```

## Arguments

- x:

  An object of class `"pulse_mosaic_types"`.

- ...:

  Unused.

- signatures:

  Signature matrix from
  [`compute_all_signatures`](https://jonjup.github.io/pulseR/reference/compute_all_signatures.md).
  With `method = "dmm"` it must carry the `"totals"` attribute, which
  subsetting or [`rbind()`](https://rdrr.io/r/base/cbind.html) drops.

- n_mosaic_types:

  Candidate counts, all \\\ge 2\\. Default 2:10.

- method:

  `"dmm"` (default): Dirichlet-multinomial mixture on the signatures
  converted back to edge pseudo-counts (Holmes et al. 2012). Memberships
  are posterior type probabilities ("which type, and how confidently").
  `"pam"`: fuzzy PAM on a signature distance; memberships are
  distance-based fuzzy degrees that depend on `fuzziness`.

- distance:

  Metric; see
  [`compute_signature_distance`](https://jonjup.github.io/pulseR/reference/compute_signature_distance.md).
  With `method = "dmm"` it is used only for saturation (estimated on at
  most 2000 rows) and, when the metric needs them, silhouettes. The full
  \\N \times N\\ matrix is built only in that last case.

- crisp:

  Logical. Hard memberships. With `"dmm"` only the returned memberships
  are hardened; selection still uses the soft fit.

- metric:

  Selection criterion: `"borda"`, `"CH_JS"`, `"R2_JS"`, `"GD5"`, `"FS"`,
  `"stability"`, `"silhouette_fuzzy"`, `"silhouette"`, `"ICL"` or
  `"BIC"`. Default `"borda"` for PAM, `"ICL"` for DMM. `"GD5"`, `"FS"`
  and `"stability"` need medoids (PAM only); `"ICL"` and `"BIC"` need a
  likelihood (DMM only).

- fuzziness:

  Numeric \\\> 1\\. Default 2. PAM only.

- stability_B:

  PAM refits on 80% subsamples of the same distance matrix for `STAB`. 0
  skips. PAM only. `STAB` measures how sensitive PAM is to the sample,
  not whether new data would give the same types. Default 10.

- sample_size:

  Objects clustered exactly. Above this the routine samples, fits on the
  sample and assigns the remainder (PAM: nearest medoid; DMM: posterior
  under the fitted mixture). `Inf` forces the exact path. Default 5000.

- dmm_control:

  Named list overriding DMM defaults: `n_start` (5), `max_iter` (500),
  `tol` (1e-5, relative log-likelihood change, as in mclust), `A_init`
  (50), `alpha_min` (1e-4), `A_max` (1e6, precision cap: the multinomial
  limit), `temperature` (`"auto"`), `calibration_B` (50), `n_scale` (1).
  `temperature` is a power tau on each unit's evidence, r_ik ∝ pi_k
  DM(x_i \| alpha_k)^tau. It acts after fitting (alpha and pi are the
  untempered estimates, because tempering inside EM merges all types
  below a critical tau) on memberships, scoring and, as tau \* logLik,
  on BIC and ICL. `"auto"`: tau = 1 / mean neighborhoods per edge, which
  undoes the repeated counting of edges by overlapping neighborhoods.
  `"calibrate"`: select k at the `"auto"` value, then choose tau for the
  selected k by minimizing the expected calibration error over
  `calibration_B` maps simulated from the fitted mixture. The simulated
  maps follow the fitted model, so this corrects sharpness from
  parameter estimation only, not model misspecification. A number in (0,
  1\] fixes tau. `n_scale` multiplies the pseudo-counts; keep it at 1
  when tempering, since both correct the same overcounting.
  `conf_weight` (0.1) weights the configuration channel against the
  tempered composition evidence when `configuration` is given. 0.1
  recovered both arrangement-only and composition-only planted zones; at
  0.3 and above the configuration channel starts to split zones on
  noise.

- seed:

  Optional integer; the caller's RNG state is restored on exit.

- verbose:

  Logical.

- configuration:

  Optional label-invariant configuration features from
  [`compute_configuration`](https://jonjup.github.io/pulseR/reference/compute_configuration.md),
  one row per signature row (`method = "dmm"` only). The mixture then
  has two channels: the signatures carry composition (which types, and
  which types touch) and `configuration` carries arrangement (patchy vs
  mixed, whatever the types are called). Each mosaic type gets a
  configuration mean and variance. Without it, zones with the same types
  in the same shares that differ only in arrangement cannot be
  separated: a patch interior looks "pure 1:1" or "pure 3:3" depending
  on its type, so one zone spreads over several types. Compute the
  signatures over a wider window (larger `k_order`) than the patch size,
  so composition describes the zone rather than one patch. Rows with
  `NA` features are dropped like `NA` signatures.
  `temperature = "calibrate"` is not available with this option. Default
  `NULL` (composition only, as before).

## Value

`print.pulse_dmm` returns `x` invisibly.

A list of class `"pulse_mosaic_types"` with `clusters` (PAM fit or
`pulse_dmm` object), `memberships`, `hard_labels`, `d_to_medoids`,
`medoid_signatures` (DMM: component mean signatures), `k_sel`,
`validity`, `saturation`, `distance`, `method`, `dmm_control` (resolved;
its `temperature` is the one the memberships use), `calibration` (`NULL`
unless `temperature = "calibrate"`: selected tau, the tau used for
selection, and the ECE table over the grid), `configuration` (`NULL`, or
the feature names, channel weight, and per-type means and variances of
the configuration features), `sampled` and `valid` (map back to rows of
`signatures`).

`print.pulse_mosaic_types` returns `x` invisibly.
