# Compute Ensemble Region Memberships via SKATER Edge Removal

For each spanning tree, removes `regions_per_partition - 1` edges to
produce `regions_per_partition` connected pieces, then records each
vertex's piece label. Edges are drawn without replacement by an
exponential race on the log propensity \\\gamma \log w_e + \alpha \log
s_e - \lambda u 1\[e \text{ within prior}\]\\, where \\s_e = n_c (N -
n_c) / N\\ is the size balance of the cut.

## Usage

``` r
compute_ensemble(
  trees,
  N_tree,
  graph,
  regions_per_partition,
  prior_strength = 0,
  weight_exponent = 4,
  verbose = TRUE,
  size_influence = 0,
  cut_rule = c("ssd", "propensity"),
  min_size = 5,
  seed = NULL
)

# S3 method for class 'pulse_ensemble'
print(x, ...)
```

## Arguments

- trees:

  A `"pulse_trees"` object.

- N_tree:

  Integer scalar. Number of spanning trees to use (must be
  `<= trees$n_trees`).

- graph:

  The parent `igraph` object the trees were sampled from. Read only when
  `cut_rule = "ssd"`, which needs the scaled environment matrix
  `graph_attr(graph, "env")` stored by
  [`add_edge_weight`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md).
  Tree edges and weights are taken from `trees`; `graph` is not checked
  against `trees`.

- regions_per_partition:

  Integer scalar \\\ge 2\\. Number of regions per tree; must not exceed
  the number of vertices.

- prior_strength:

  Non-negative numeric scalar \\\lambda\\. Lowers the log cutting
  propensity of within-prior edges by \\\lambda\\ standard deviations of
  the environmental term \\\gamma \log w\\, computed per tree: the same
  unit as `size_influence`, so a value means the same on any graph.
  \\\lambda = 0\\ (default) ignores the prior; \\\lambda = 1\\ makes a
  within-prior edge as hard to cut as an edge one standard deviation
  lighter on the log scale. If that spread is zero
  (`weight_exponent = 0` or constant weights), one unit halves the
  propensity instead, with a warning.

- weight_exponent:

  Non-negative numeric scalar \\\gamma\\, an inverse temperature. It
  multiplies the whole log cut propensity. The size term and the prior
  shift are both expressed in \\u = \mathrm{sd}(\gamma \log w)\\, so for
  \\\gamma \> 0\\ \$\$\log \pi_e = \gamma \left\[\log \tilde w_e +
  \texttt{size\\influence} \tfrac{\sigma}{\sigma_s} \log s_e - \lambda
  \sigma \\ 1\[e \in \text{prior}\]\right\], \quad \sigma =
  \mathrm{sd}(\log \tilde w).\$\$ `size_influence` and `prior_strength`
  decide which edges are preferred. \\\gamma\\ decides how strongly that
  preference is followed. \\\gamma \to 0\\ approaches uniform cuts, and
  \\\gamma \to \infty\\ approaches deterministic removal of the
  top-scoring edges. Those are the heaviest edges only when
  `size_influence = 0` and `prior_strength = 0`. Raising \\\gamma\\ does
  not shift emphasis from size to environment. At \\\gamma = 0\\ cuts
  are uniform and `size_influence` is ignored. `prior_strength` falls
  back to one halving per unit.

- verbose:

  Logical. Default `TRUE`.

- size_influence:

  Non-negative numeric. Spread of the size term \\\alpha \log s_e\\
  relative to the spread \\u\\ of the environmental term \\\gamma \log
  w\\, per tree. Default (0) ignores piece size.

- cut_rule:

  `"propensity"`: the `regions_per_partition - 1` cuts of a tree are
  drawn at once by the exponential race above. `"ssd"` (default): cuts
  are drawn one at a time, each by an exponential race on the Ward
  reduction in within-piece sum of squares of
  `graph_attr(graph, "env")`, recomputed after every cut;
  `weight_exponent`, `size_influence` and `prior_strength` act on that
  gain in the same units. Needs the environment matrix that
  [`add_edge_weight`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md)
  or [`set_env`](https://jonjup.github.io/pulseR/reference/set_env.md)
  stores on the graph.

- min_size:

  Integer \\\ge 1\\. Smallest allowed piece. Used only by
  `cut_rule = "ssd"`, where cuts are sequential. Default 5.

- seed:

  Optional integer seed. One stream drives the whole call; the caller's
  RNG state is restored on exit. `NULL` (default) uses the current
  stream, so [`set.seed()`](https://rdrr.io/r/base/Random.html) before
  the call still works.

- x:

  An object of class `"pulse_ensemble"`.

- ...:

  Further arguments passed to or from other methods (unused).

## Value

An object of class `"pulse_ensemble"`: a list with

- `memberships`:

  Integer matrix (`N x N_tree`). Each column is a region assignment from
  one spanning tree.

- `N_tree`:

  Ensemble size used.

- `regions_per_partition`:

  Number of regions per tree.

- `n_members`:

  Number of columns.

- `weight_exponent`:

  \\\gamma\\ used.

- `n_vertices`:

  Number of vertices.

- `prior_strength`:

  The prior strength used.

- `chance_coassoc`:

  Per-column chance co-association \\p\_{0,t} = \sum_r (n_r / N)^2\\;
  its mean is the reference scale for cohesion.

- `cut_rule`, `min_size`:

  The cut settings used.

`print.pulse_ensemble` returns `x` invisibly.

## Details

The exponential race (Efraimidis and Spirakis 2006) draws edges without
replacement with probabilities proportional to \\\pi_e\\. Without the
size term, most cuts would split off a leaf or a short branch: a
spanning tree has far more edges near its tips than edges that split it
into two sizable halves.
