# Choosing and checking the number of regions

The number of regions, `k`, is probably the most consequential parameter
that users need to choose in pulseR. Is not most clustering applications
there is no single correct value. In some cases users might already know
the number of regions they need through their study design or relations
to previous typologies. For all other, pulseR provides tools to evaluate
different options for `k`.

| Question | Function | Cost | What it cannot tell you |
|----|----|----|----|
| Which candidate `k` fits best? | [`tune_regions()`](https://jonjup.github.io/pulseR/reference/tune_regions.md) (or [`get_regions()`](https://jonjup.github.io/pulseR/reference/get_regions.md) with several `final_regions`) | Minutes | Whether any `k` beats no structure. |
| Does a fit beat data with no regions? | [`compute_null_baseline()`](https://jonjup.github.io/pulseR/reference/compute_null_baseline.md) | `B` times one tuning pass | How many regions there are. |
| Which `k` does the data support? | [`suggest_regions()`](https://jonjup.github.io/pulseR/reference/suggest_regions.md) | `B` pipeline reruns | Anything for edge weights that are not Euclidean distances (for example GDM). Experimental. |

We go through these tools in this order. Each one is cheaper than the
next.

## How this article was built

Some of these steps take a while, so they ran once ahead of time and the
results are read from a file. The chunks below show exactly the code
that produced them. The precompute ran on 2026-12-14 with pulseR 0.101.0
(R version 4.6.2 (2026-10-29 ucrt)). These were the settings:

``` r

cfg <- list(
  n_trees     = 200,       # trees sampled once and reused by every function
  N_tree      = 100,       # ensemble size used for all fits
  k_true      = 4,         # planted regions in the shapes landscape
  k_check     = 6,         # largest k we expect to report (ensemble-size check)
  k_range     = 2:10,      # candidate numbers of regions (tuning, null)
  k_suggest   = 1:10,      # candidate range for suggest_regions(); 1 = no regions
  stability_B = 10,        # split-half repeats behind STAB
  B           = 19,        # null replicates; smallest p-value is 1 / (B + 1)
  seed        = 1
)
```

Why `B = 19`? With `B` null replicates, the smallest p-value you can get
is $`1 / (B + 1)`$. So 19 is the smallest number that allows a test at
the 5% level at all. Of course there is nothing special about the 5%
threshold. For publications, larger `B` are advisable but very large
values (e.g., 999) will often be computationally infeasible.

## The example landscape

To judge a tool that picks `k`, we need a landscape where we know the
right answer. So instead of real data, we draw a simple one. It is a 30
× 30 grid of cells with four regions: a disc, a square, a triangle, and
the background around them. Each non-background region shifts the mean
of one of three predictors by three noise SDs. The right answer is
therefore `k = 4`.

``` r

# A 30 x 30 grid of 1 km cells with four planted regions: a disc, a square,
# a triangle and the background around them. Each region shifts the mean of
# one of three predictors by `contrast` noise SDs; the background has none.
make_shapes <- function(nx = 30, ny = 30, contrast = 3, seed = 1) {
  set.seed(seed)
  bb    <- sf::st_bbox(c(xmin = 0, ymin = 0, xmax = nx * 1000, ymax = ny * 1000),
                       crs = sf::st_crs(3035))
  cells <- sf::st_make_grid(sf::st_as_sfc(bb), n = c(nx, ny))
  xy    <- sf::st_coordinates(sf::st_centroid(cells)) / 1000     # km
  x <- xy[, 1]; y <- xy[, 2]
  region <- rep(1L, nrow(xy))                                     # 1 = background
  region[(x - 8)^2 + (y - 21)^2 <= 5.5^2]           <- 2L        # disc
  region[x >= 17 & x <= 27 & y >= 17 & y <= 27]     <- 3L        # square
  region[x + y <= 14]                                <- 4L        # triangle
  means <- rbind(c(0, 0, 0), c(contrast, 0, 0), c(0, contrast, 0), c(0, 0, contrast))
  X <- means[region, ] + matrix(rnorm(nrow(xy) * 3), ncol = 3)   # noise, SD 1
  colnames(X) <- paste0("v", 1:3)
  sf::st_sf(ID = seq_len(nrow(xy)), as.data.frame(X), true_region = region,
            geometry = cells)
}
shapes <- make_shapes()
table(shapes$true_region)
```

![Map of the 30 by 30 example grid with four planted regions: a disc at
the upper left, a square at the upper right, a triangle in the lower
left corner, and the background around
them.](choosing-k_files/figure-html/shapes-map-1.png)

Now we build the graph and sample the trees. The trees are sampled once
and reused by every function below. That way, differences between the
results come from the methods, not from different random trees.

``` r

net   <- build_network(shapes, verbose = FALSE)
g     <- add_edge_weight(net, variables = c("v1", "v2", "v3"), verbose = FALSE)
trees <- sample_spanning_trees(g, n = cfg$n_trees, seed = cfg$seed, verbose = FALSE)
```

Before asking how to *choose* `k`, a quick sanity check: if we tell
pulseR the right answer, does it find the shapes?

``` r

fit_true <- get_regions(g, final_regions = cfg$k_true, N_tree = cfg$N_tree,
                        trees = trees, seed = cfg$seed, verbose = FALSE)
recover_tab <- table(fit = fit_true$hard_labels, truth = shapes$true_region)
```

    #>    truth
    #> fit   1   2   3   4
    #>   1   1   0   0 103
    #>   2 598   2  11   2
    #>   3   6  86   0   0
    #>   4   2   0  89   0

``` r

# pc$recover$labels
image(seq_len(dims[["nx"]]), seq_len(dims[["ny"]]),
      matrix(pc$recover$labels, dims[["nx"]], dims[["ny"]]),
      col = c("#e7e7e7", "#257de0", "#f47230", "#2aa198"),
      axes = FALSE, xlab = "", ylab = "", asp = 1, main = "Planted regions",
      font.main = 1, cex.main = 0.95, col.main = ink1)
```

![](choosing-k_files/figure-html/unnamed-chunk-1-1.png)

Each fitted region should sit in a single column of this table. Id
doesn’t matter if the labels agree between fit and truth. All that
matters is that each row and each column is dominated by one cell. Here
this is the case, so the method can find the regions once `k` is right,
and the rest of this article is only about getting `k` right.

## 0. Is the ensemble large enough?

Before we ask how many regions there are, we need to make sure the
ensemble itself is stable, i.e., whether adding more trees will
significantly alter our answer. pulseR includes the function
[`check_ensemble_size()`](https://jonjup.github.io/pulseR/reference/check_ensemble_size.md)
for this purpose. It splits the trees at random into two disjoint halves
$`T_A`$ and $`T_B`$ of size $`M`$, builds a consensus partition
$`\hat c(\cdot)`$ from each half, and compares the two:

``` math
\mathrm{ARI}_{\text{split}}(M) = \mathrm{ARI}\!\left(\hat c(T_A),\ \hat c(T_B)\right).
```

ARI is the adjusted Rand index: 0 for chance agreement, 1 for identical
partitions (the formula is in `vignette("existing-typology")`). This is
repeated for growing $`M`$ values, and averaged over `B` random splits
(defaults: 3). If the ensemble is large enough, adding trees should stop
changing the answer. So the run counts as converged when the last step
in $`M`$ raises the mean ARI by less than `tol` (default: 0.01).
Convergence at one `k` does not guarantee it at another, so which `k`
should you check? At this point we dont even have an estimate of `k`. So
run it now at a provisional upper `k`, and again at your final `k`
before you report it. More regions mean more boundaries, and those
usually need more trees to settle, thus using the provisional upper
value of `k` is a good starting heuristic. However, above the optimal,
and in this simulated example, *true* number of regions, the extra cuts
fall in areas where differences between cut position are small to
negligible. Split-half ARI then levels off below 1, however many trees
you add. Here we run the check at the planted `k = 4` and at `k = 6` to
show the difference. Here we use `k = 6`, a little above the answer we
know to be true.

``` r

fit_k   <- get_regions(g, final_regions = cfg$k_check, N_tree = cfg$n_trees, trees = trees,
                       seed = cfg$seed, verbose = FALSE)
size_k4  <- check_ensemble_size(fit_k$ensemble, k = 4, graph = g,
                               seed = cfg$seed, verbose = FALSE)
size_k6  <- check_ensemble_size(fit_k$ensemble, k = 6, graph = g,
                               seed = cfg$seed, verbose = FALSE)
```

| N_tree | mean_ARI | min_ARI | max_ARI |   gain |
|-------:|---------:|--------:|--------:|-------:|
|     12 |    0.812 |   0.770 |   0.874 |     NA |
|     25 |    0.902 |   0.856 |   0.977 |  0.091 |
|     50 |    0.950 |   0.868 |   0.997 |  0.048 |
|    100 |    0.867 |   0.793 |   0.997 | -0.083 |

For comparison, this is the table for `k=4`.

| N_tree | mean_ARI | min_ARI | max_ARI |  gain |
|-------:|---------:|--------:|--------:|------:|
|     12 |    0.948 |   0.917 |   0.967 |    NA |
|     25 |    0.985 |   0.982 |   0.989 | 0.037 |
|     50 |    0.992 |   0.989 |   0.996 | 0.006 |
|    100 |    0.996 |   0.993 |   1.000 | 0.005 |

What if the curve flattens out below 1? That is not a problem of
ensemble size. The `search_floor` is the ARI between two consensus runs
on the *same* trees, just with different random restarts of the search.
If the split-half ARI sits close to that floor, more trees will not
help. For the `k=6` case it is 0.805 and for `k=4` 1.000. What is left
is either search noise (raise `n_runs`) or real ambiguity between
partitions that are almost equally good.

## 1. Which candidate `k` fits best?

The most intuitive approach to find the best `k` is probably to just fit
regions with different `k`s and compare them. If you give a vector to
any of the
[`get_regions()`](https://jonjup.github.io/pulseR/reference/get_regions.md)
arguments `final_regions`, `N_tree`, `regions_per_partition`, or
`weight_exponent`, that argument becomes a search axis. If you leave
`regions_per_partition` at its default, each `k` gets its own `3k`
regions per partition.

``` r

tuned <- tune_regions(g, trees, N_tree = cfg$N_tree, final_regions = cfg$k_range,
                      stability_B = cfg$stability_B, seed = cfg$seed, verbose = FALSE)
```

Two indices score every candidate by looking at the regions from two
different angles.

**CH_FIT** asks: how well do the regions summarize the predictors? It is
the Calinski-Harabasz (CH) of the hard labels, on the matrix $`X`$ that
the edge weights were computed from. With $`\bar x`$ the overall mean,
$`\bar x_r`$ the mean of region $`r`$ and $`c_i`$ the region of unit
$`i`$,

``` math
\mathrm{SST} = \sum_i \lVert x_i - \bar x \rVert^2,
\qquad
\mathrm{SSW} = \sum_i \lVert x_i - \bar x_{c_i} \rVert^2,
\qquad
\mathrm{SSB} = \mathrm{SST} - \mathrm{SSW},
```

``` math
\mathrm{CH\_FIT} = \frac{\mathrm{SSB} / (k - 1)}{\mathrm{SSW} / (N - k)}.
```

Big between-region differences and small within-region spread give a
high CH_FIT.

**STAB** asks: would new trees and new cuts give the same regions? It is
the same split-half ARI as in section 0, but at the full ensemble size
and averaged over `stability_B` random splits $`b`$ (default: 19):

``` math
\mathrm{STAB} = \frac{1}{B_s} \sum_{b=1}^{B_s} \mathrm{ARI}\!\left(\hat c(T_A^{(b)}),\ \hat c(T_B^{(b)})\right).
```

The default `tuning_metric = "borda"` combines the two. Each index ranks
the candidates, and the score is the mean rank, with the best candidate
on an index getting the highest rank:

``` math
\text{score}(k) = \frac{1}{|V|} \sum_{v \in V} \operatorname{rank}_v(k),
\qquad V = \{\text{CH_FIT}, \text{STAB}\}.
```

The candidate with the highest score wins.

| final_regions |  CH_FIT |  STAB | score |
|--------------:|--------:|------:|------:|
|             2 | 157.059 | 0.642 |  -6.5 |
|             3 | 196.740 | 0.971 |  -2.5 |
|             4 | 249.948 | 0.979 |  -1.5 |
|             5 | 193.548 | 0.981 |  -2.0 |
|             6 | 155.670 | 0.794 |  -6.5 |
|             7 | 133.689 | 0.858 |  -6.0 |
|             8 | 116.584 | 0.896 |  -5.5 |
|             9 | 100.553 | 0.888 |  -6.5 |
|            10 |  89.652 | 0.832 |  -8.0 |

![Two line charts of CH_FIT and STAB against the number of regions k. A
dashed vertical line marks the k chosen by the Borda
rule.](choosing-k_files/figure-html/tune-plot-1.png)

The dashed line marks the Borda winner, `k =` 4. Notice that the
candidates go well beyond 4, up to 10. That is deliberate. If the winner
sits at the largest candidate, you cannot tell whether it is the best
`k` or just the edge of your search. So always search past the `k` you
expect, and widen the range if the winner lands on its edge.

### What CH_FIT and STAB cannot tell you

While this approach is intuitive it doesn’t tell you whether there is a
pattern at all. It tells you the best `k` among those you testsed but
not whether that `k` is any good. You also should be careful when using
this to tune the `weight_exponent` argument indices. With
`cut_rule = "ssd"`, the probability of a cut is built from the same
sum-of-squares gain that CH_FIT rewards. A larger exponent therefore
scores higher by construction. Another weakness of the scoring system
are ties, so please do read the scores and not only the winner. If
several numbers of regions have comparable values to the winner, looking
at the regions and evaluating them with subject knowledge is preferable.

``` r

by_ntree <- tune_regions(g, trees, N_tree = c(25, 50, 100, 200), final_regions = 4,
                         stability_B = 19, seed = 1, verbose = FALSE)
```

| N_tree |  CH_FIT |  STAB |
|-------:|--------:|------:|
|    200 | 249.948 | 0.984 |
|    100 | 249.948 | 0.979 |
|     50 | 249.948 | 0.970 |
|     25 | 250.001 | 0.900 |

`CH_FIT` is identical from 50 trees upward, so the consensus partition
no longer changes. `STAB` jumps from 0.80 at 25 trees to about 0.97 at
50, then flattens. Tuning on `STAB` would choose 100 trees, but the gap
to 50 and 200 is about 0.01. That is noise, not a better ensemble.
Choose `N_tree` by convergence (section 0), not by tuning.

## 2. Does any `k` beat data with no regions?

A ranking always has a winner. What it cannot say is “none of these is
any good”. For that we need something to compare against: data that look
like ours but have no regions.

That is what
[`compute_null_baseline()`](https://jonjup.github.io/pulseR/reference/compute_null_baseline.md)
builds. The trick is to keep everything about the predictors except
their arrangement in space.

It uses spectral randomisation (Wagner and Dray 2015). First, the
predictors are written in terms of Moran eigenvectors $`v_j`$, the
spatial patterns of the graph, sorted from the broadest to the finest:

``` math
X = \mathbf{1}\mu^\top + \sum_j v_j\, c_j^\top.
```

$`\mu`$ holds the column means and $`c_j`$ the coefficients of all
columns on eigenvector $`j`$. A null replicate flips the sign of each
eigenvector’s contribution at random:

``` math
X^{*} = \mathbf{1}\mu^\top + \sum_j \varepsilon_j\, v_j\, c_j^\top,
\qquad \varepsilon_j \in \{-1, +1\}.
```

The amount of each spatial pattern stays the same, but where its highs
and lows fall changes. So every column keeps its mean, variance and
Moran’s I, and the columns keep their covariances. What is lost is the
arrangement. The whole Level 1 pipeline then reruns on $`X^{*}`$. The
result shows what CH_FIT and STAB look like for data that are just as
spatially smooth as yours, but without discrete regions.

Why not just shuffle the rows? Because that destroys all spatial
autocorrelation. Even a smooth landscape without any regions would beat
that null easily.

``` r

null_fit <- compute_null_baseline(g, final_regions = cfg$k_range, N_tree = cfg$N_tree,
                                  B = cfg$B, stability_B = cfg$stability_B,
                                  observed = tuned, seed = cfg$seed, verbose = FALSE)
```

| final_regions | criterion | observed | null_mean | null_95 |  excess |   p | n_fail |
|--------------:|:----------|---------:|----------:|--------:|--------:|----:|-------:|
|             2 | CH_FIT    |  157.059 |   110.145 | 134.953 |  46.914 | 0.1 |      0 |
|             2 | STAB      |    0.642 |     0.830 |   0.984 |  -0.188 | 0.9 |      0 |
|             3 | CH_FIT    |  196.740 |    95.321 | 113.057 | 101.419 | 0.1 |      0 |
|             3 | STAB      |    0.971 |     0.892 |   0.985 |   0.079 | 0.3 |      0 |
|             4 | CH_FIT    |  249.948 |    89.904 | 106.746 | 160.045 | 0.1 |      0 |
|             4 | STAB      |    0.979 |     0.848 |   0.955 |   0.131 | 0.1 |      0 |
|             5 | CH_FIT    |  193.548 |    76.971 |  87.416 | 116.576 | 0.1 |      0 |
|             5 | STAB      |    0.981 |     0.851 |   0.944 |   0.131 | 0.1 |      0 |
|             6 | CH_FIT    |  155.670 |    69.107 |  80.773 |  86.563 | 0.1 |      0 |
|             6 | STAB      |    0.794 |     0.878 |   0.963 |  -0.084 | 0.9 |      0 |
|             7 | CH_FIT    |  133.689 |    63.161 |  68.814 |  70.528 | 0.1 |      0 |
|             7 | STAB      |    0.858 |     0.864 |   0.955 |  -0.005 | 0.8 |      0 |
|             8 | CH_FIT    |  116.584 |    58.538 |  62.976 |  58.046 | 0.1 |      0 |
|             8 | STAB      |    0.896 |     0.862 |   0.932 |   0.033 | 0.5 |      0 |
|             9 | CH_FIT    |  100.553 |    54.414 |  59.189 |  46.139 | 0.1 |      0 |
|             9 | STAB      |    0.888 |     0.804 |   0.885 |   0.084 | 0.2 |      0 |
|            10 | CH_FIT    |   89.652 |    51.887 |  54.864 |  37.765 | 0.1 |      0 |
|            10 | STAB      |    0.832 |     0.777 |   0.858 |   0.055 | 0.3 |      0 |

How to read this table. Let $`T_{\text{obs}}`$ be the observed value of
an index, and $`T_b`$ its value in null replicate $`b`$.

**`excess`** is the distance from the null mean, signed so that positive
always means “better than the null”:

``` math
\text{excess} = \pm\left(T_{\text{obs}} - \frac{1}{n_{\text{null}}}\sum_b T_b\right).
```

**`p`** is the share of replicates that do at least as well as the
observation, with the observation counted in. Sometimes a null replicate
cannot be split into `k` regions at all, and fails. We count those
failures as “at least as good”, which makes the test conservative:

``` math
p = \frac{1 + n_{\ge} + n_{\text{fail}}}{n_{\text{null}} + n_{\text{fail}} + 1},
\qquad
p_{\text{drop}} = \frac{1 + n_{\ge}}{n_{\text{null}} + 1}.
```

$`n_{\ge}`$ is the number of successful replicates at least as good as
observed. `p_drop` just leaves the failures out. Look at `n_fail` first;
when it is 0 the two agree.

**The smallest possible `p`** is $`1/(B+1)`$, here 0.100.

![Two panels, CH_FIT and STAB against k. In each, the observed value is
a coloured line and the null mean and null 95 percent bound are grey
lines.](choosing-k_files/figure-html/null-plot-1.png)

One thing this test does *not* do is choose `k`. A small `p` at several
`k` only says that all of those `k` beat “no regions”. Use it as a gate.
If no `k` passes, the data do not support discrete regions at this
resolution, and picking a different `k` will not change that.

### When the “no regions” null is too easy to beat

There is one known gap in this null. It keeps how much of each spatial
pattern there is, but flips where it points. A smooth one-way gradient
therefore turns into a patchy field with the same spectrum, which
contiguous regions fit less well. So a gradient without any regions can
beat the null. The test then says “non-random spatial structure”, which
is true, but that strcture is not well captured in regions.

If a broad trend is plausible in your data, `null_trend = m` takes it
out of the test. It keeps the signs of the first $`m`$ eigenvectors, the
broadest patterns, fixed in every replicate and flips only the rest:

``` math
\varepsilon_j = +1 \text{ for } j \le m,
\qquad
\varepsilon_j \in \{-1, +1\} \text{ at random for } j > m.
```

A broad gradient then appears in every null replicate as well, and no
longer counts as evidence. There is a price: broad regional signal lives
in those same eigenvectors, so power falls as $`m`$ grows. There is no
universal good value for $`m`$. Choose it on simulated landscapes that
resemble yours, *before* you look at the real data, so the choice cannot
depend on the result you hoped for.

## 3. Which `k` does the data support?

So far we have a ranking that cannot say “none”, and a test that cannot
say “how many”.
[`suggest_regions()`](https://jonjup.github.io/pulseR/reference/suggest_regions.md)
tries to do both at once.

The idea comes from the gap statistic (Tibshirani, Walther and Hastie
2001). As you add regions, the within-region sum of squares $`W_k`$
always falls. The question is whether it falls *faster than it would on
data without regions*.

To make the candidates comparable, pulseR builds one nested path of
partitions. A single ensemble is summarised once at `k_base` regions (by
default twice the largest candidate). Then the two adjacent regions
$`a`$ and $`b`$ that are cheapest to merge are merged, step by step. The
cost of a merge is the Ward cost, the increase in $`W`$:

``` math
\Delta W_{ab} = \frac{n_a\, n_b}{n_a + n_b}\, \lVert \bar x_a - \bar x_b \rVert^2.
```

Every candidate `k` is then scored on the same ensemble. The same path
is built on each of $`B`$ spectrally randomised data sets, with the same
kind of null as in section 2, drawn afresh here. The gap at `k` is how
much faster $`W`$ falls on the real data than on the nulls:

``` math
\mathrm{gap}_k = \frac{1}{B}\sum_{b=1}^{B} \log\frac{W^{(b)}_k}{W^{(b)}_1} \;-\; \log\frac{W_k}{W_1},
\qquad
\mathrm{se}_k = \operatorname{sd}_b\!\left(\log\frac{W^{(b)}_k}{W^{(b)}_1}\right)\sqrt{1 + \frac{1}{B}}.
```

A large gap means the real data gain much more from `k` regions than
smooth data without regions would.

The default rule, `gap_global`, then picks the smallest `k` that is
“about as good” as the best one. With $`k^{*}`$ the `k` with the largest
gap:

``` math
\hat k = \min\left\{ k : \mathrm{gap}_k \ge \mathrm{gap}_{k^{*}} - \mathrm{se}_{k^{*}} \right\}.
```

All `k` that pass this condition form the plausible set (`in_gap_set`).

``` r

sug <- suggest_regions(g, k_range = cfg$k_suggest, N_tree = cfg$N_tree, trees = trees,
                       B = cfg$B, seed = cfg$seed, verbose = FALSE)
```

|   k |   gap | gap_se | in_gap_set | merge_p |
|----:|------:|-------:|:-----------|--------:|
|   1 | 0.000 |  0.000 | FALSE      |      NA |
|   2 | 0.085 |  0.019 | FALSE      |     0.1 |
|   3 | 0.207 |  0.030 | FALSE      |     0.1 |
|   4 | 0.362 |  0.035 | TRUE       |     0.1 |
|   5 | 0.328 |  0.033 | TRUE       |     1.0 |
|   6 | 0.297 |  0.033 | FALSE      |     1.0 |
|   7 | 0.274 |  0.031 | FALSE      |     1.0 |
|   8 | 0.254 |  0.030 | FALSE      |     1.0 |
|   9 | 0.239 |  0.029 | FALSE      |     1.0 |
|  10 | 0.226 |  0.024 | FALSE      |     1.0 |

![Gap against k with one standard error bars. Filled points are in the
plausible set. A dashed line marks the suggested
k.](choosing-k_files/figure-html/suggest-plot-1.png)

The suggestion here is `k =` 4, for four planted regions. The same rule
about edges applies: a suggestion at the largest `k` in `k_range` means
“at least this many”, and you should search further.

## 4. Where the criteria fail

All of these tools are only useful if you know how they behave when
there is nothing to find, or when the signal is weak. We tested that on
many simulated landscapes; the full design and results are in the
supplementary material of the pulseR paper \[add link\]. Shortly, on
landscapes without any structure, the CH_FIT test rejected the null of
“no regions” in 3 of 97 runs (3.1%, 95% CI 0.6–8.8%), close to the
nominal 5%. With weak regions, it rejected the null in 78 of 97 runs
(80%). The CH_FIT test rejected the null in all 97 landscapes that had a
smooth gradient and no regions. A significant result therefore means
non-random spatial structure, which need not be regions. That is what
`null_trend` (section 2) is for. STAB has little power as a test. With
few splits, it rejected in only 2–10% of landscapes of every type, with
or without regions. So you should use it to compare candidates, not to
test against the null.
[`suggest_regions()`](https://jonjup.github.io/pulseR/reference/suggest_regions.md)
errs towards too few regions when the signal is weak. From moderate
contrast on, its suggestion was closer to the truth than simply taking
the middle candidate (mean absolute error 0.78 against 1.20), and at
strong contrast it was exact in 96% of landscapes. With little or no
signal it suggested too few regions (on average 1.8 too few without any
signal).

## 5. What to report

When you report on how you decided on your nimber of regions you should
optimally report: the range of `k` values you evaluated, CH_FIT and STAB
for each candidate, with `N_tree`, excess over the null and `p` at the
reported `k`, with `B`, `null_trend`, the
[`suggest_regions()`](https://jonjup.github.io/pulseR/reference/suggest_regions.md)
suggestion, and its plausible set.

## References

Tibshirani R, Walther G, Hastie T (2001). Estimating the number of
clusters in a data set via the gap statistic. *Journal of the Royal
Statistical Society B* 63:411-423.

Wagner HH, Dray S (2015). Generating spatially constrained null models
for irregularly spaced data using Moran spectral randomization methods.
*Methods in Ecology and Evolution* 6:1169-1178.
