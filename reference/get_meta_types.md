# Merge local types into cross-cutting meta-types

Groups the local types of all regions by how much their fitted densities
overlap, producing a smaller set of classes that recur across regions.

## Usage

``` r
get_meta_types(
  local,
  n_meta_types = 2:12,
  max_confined = 0.2,
  rule = c("gap", "crossing"),
  sensitivity = c(0.1, 0.2, 0.3),
  method = c("bhattacharyya", "wasserstein", "empirical"),
  env = NULL,
  n_sample = 20000L,
  seed = NULL,
  linkage = c("average", "ward.D", "single", "complete", "mcquitty", "median",
    "centroid", "ward.D2"),
  distance = NULL,
  variables = NULL
)

# S3 method for class 'pulse_meta_types'
print(x, ...)
```

## Arguments

- local:

  A `"pulse_local_types"` object.

- n_meta_types:

  Integer vector. One value fixes the number of meta-types. Several
  values (default `2:12`) are candidates: the largest one whose confined
  mass is at most `max_confined` is chosen. Confined mass is the share
  of unit membership held by meta-types that occur in one region only.
  Coarse cuts always cross regions, so the rule takes the finest cut
  that still does. Warns if no candidate passes or the largest one does.

- max_confined:

  Threshold for candidate selection, in \\\[0, 1\]\\. Default 0.2. Some
  confinement is real, so 0 is usually too strict.

- rule:

  How to choose among several `n_meta_types`. `"crossing"`: the finest
  cut whose confined mass is at most `max_confined`. `"gap"` (default):
  cut where the tree has its largest jump in merge height, that is,
  between the last merge of similar types and the first merge of
  dissimilar ones. Crossing only says a meta-type is not a stand-in for
  a region; it does not say the meta-type is homogeneous, so it keeps
  accepting finer splits of one recurring type. The gap rule does not
  need several regions. The crossing diagnostics stay in `selection` and
  `crossing` either way. Ignored when `n_meta_types` is a single value.

- sensitivity:

  Thresholds at which the selection is re-read from `selection`, without
  refitting. Default `c(0.1, 0.2, 0.3)`.

- method, env, n_sample, seed:

  Passed to
  [`compute_local_type_distance`](https://jonjup.github.io/pulseR/reference/compute_local_type_distance.md).

- linkage:

  Passed to [`hclust`](https://rdrr.io/r/stats/hclust.html). Default
  `"average"`, which merges on mean overlap and does not chain the way
  single linkage would. `"centroid"` and `"median"` are not monotone: a
  later merge can sit lower than an earlier one (an inversion), so
  height gaps can be negative. If the tree has inversions,
  `rule = "gap"` stops, and the other rules warn and set `gap_ratio` to
  `NA`.

- distance:

  Optional precomputed `dist` over local types, in place of recomputing
  one.

- variables:

  Optional subset of `local$variables` to compare the local types on;
  passed to
  [`compute_local_type_distance`](https://jonjup.github.io/pulseR/reference/compute_local_type_distance.md).
  Ignored when `distance` is given.

- x:

  An object of class `"pulse_meta_types"`.

- ...:

  Unused.

## Value

An object of class `"pulse_meta_types"`:

- `memberships`:

  N x n_meta_types matrix. Rows sum to one, exactly, by summing
  local-type columns.

- `hard_labels`, `certainty`:

  Row argmax and its value.

- `entropy`:

  Row entropy of `memberships`, normalized by \\\log\\ `n_meta_types`.

- `key`:

  Local type, its region, and its meta-type.

- `crossing`:

  Regions represented in each meta-type, and the ARI between the
  meta-type and region labelings OF THE LOCAL TYPES. Low ARI is the
  goal: it means meta-types are not region proxies.

- `n_meta_types`:

  Number of meta-types.

- `selection`:

  Per candidate: confined mass, share of single-region meta-types,
  regions per meta-type, ARI with region, silhouette, whether it passes,
  and `height_gap`, the jump in merge height at that cut. `NULL` for a
  single value outside 2 to (number of local types - 1).

- `sensitivity`:

  Per threshold: chosen n_meta_types, confined mass, unweighted and
  mass-weighted ARI, silhouette. Attribute `stable` is TRUE if every
  threshold picks the same cut. `NULL` if `n_meta_types` was fixed.

- `rule`:

  How `n_meta_types` was chosen.

- `hclust`, `distance`:

  The tree and the distance used.

- `method`:

  Distance method used.

- `parent`:

  The local-type key of `local`.

- `gap_ratio`:

  Largest height gap among the candidate cuts, divided by their median
  gap. Large values mean the tree has one clear cut; values near 1 mean
  no cut stands out, so treat the chosen `n_meta_types` with caution.
  Computed under either rule. `NA` with fewer than two candidates or
  when the tree has inversions (see `linkage`).

- `variables`:

  Variables the local-type distance was computed on. `NULL` when
  `distance` was given without that attribute.

`print.pulse_meta_types` returns `x` invisibly.
