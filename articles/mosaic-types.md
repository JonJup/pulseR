# Mosaic types in depth

Regions tell you *where* you are. Local types tell you *what* a single
unit is like. Mosaic types answer a third question: what does the
landscape *around* a unit look like? Which types occur in the
neighbourhood, in what shares, and which of them sit next to each other?

Mosaic types are the most novel contribution to ecological
classification in the pulseR framework. They only work build on an
existing layer of classes instead of directly relying on environmental
or biotic variables. While the fundamental ideas are not completely new,
they are likely less familiar to many users and we thus want to take
this space to highlight them further.

Mosaic types are related to the idea of a landscape mosiac …

Think of two valleys that both have forest, meadow and wetland in about
the same amounts. In one valley the wetland is a single large block. In
the other it is scattered in small patches between the meadows. A
per-unit typology sees no difference. A mosaic typology should.

Level 3 is also the level with the most settings and the least obvious
ways to go wrong.
[`vignette("pulseR")`](https://jonjup.github.io/pulseR/articles/pulseR.md)
runs it with the defaults and moves on. Here we take our time and
highlight what each setting does, how you can tell that something went
wrong, and how to fix that.

If you are here because something already looks off, this table is the
short version:

| Symptom | Likely cause | Check | Change |
|----|----|----|----|
| The mosaic map copies the region map | Signatures built on local types | [`crosswalk_types()`](https://jonjup.github.io/pulseR/reference/crosswalk_types.md) of the mosaic against the regions | Build signatures on meta-types |
| Printed saturation above 0.3 | Too many classes for the window | `SAT` in `mos$validity` | Raise `k_order`, smooth, or use fewer classes |
| A few huge blobs, little contrast | `k_order` too large | `contrast` in [`check_k_order()`](https://jonjup.github.io/pulseR/reference/check_k_order.md) | Lower `k_order` |
| Speckled map, unstable types | `k_order` too small | `SAT`, `R2_JS` in [`check_k_order()`](https://jonjup.github.io/pulseR/reference/check_k_order.md) | Raise `k_order` |
| Zones with the same types in the same shares are merged or split | Composition cannot see arrangement | [`compute_configuration()`](https://jonjup.github.io/pulseR/reference/compute_configuration.md) | Pass `configuration =` |
| Memberships look too confident | Overlapping windows count each edge many times | `mos$dmm_control$temperature` | See `vignette("reading-memberships")` |

``` r

library(pulseR)
```

## What goes in

Level 3 does not look at the predictors at all. It looks at the *types*
from the earlier levels and asks how they are arranged. So the first
decision is which types to feed it. That decision matters more than any
setting further down.

We run the usual `pulse_grid` pipeline up to the meta-types.

``` r

net <- build_network(pulse_grid, verbose = FALSE)
g   <- add_edge_weight(net, variables = c("temp", "prec"), verbose = FALSE)
reg <- get_regions(g, final_regions = 3, N_tree = 50, seed = 1, verbose = FALSE)
loc <- get_local_types(pulse_grid, regions = reg, units = g,
                       variables = c("temp", "prec"), n_local_types = 1:4)
met <- get_meta_types(loc, n_meta_types = 2:min(4, nrow(loc$key) - 1), seed = 1)
#> Warning: The largest height gap is at n_meta_types = 4, the largest candidate.
#> A finer cut may have a larger gap; extend `n_meta_types`.

mi <- as_mosaic_input(met)
mi
#> <pulse_mosaic_input>  300 units x 4 classes | level = meta
#>   signature bins: 10 | row sums in [1.000, 1.000]
#>   classes have no parent region (they cross regions, or none is known)
```

[`as_mosaic_input()`](https://jonjup.github.io/pulseR/reference/as_mosaic_input.md)
turns any earlier level into a membership matrix $`P`$ with one row per
unit and one column per class. We write $`p_{ua}`$ for the membership of
unit $`u`$ in class $`a`$. You have three sensible choices for what the
classes are.

- **Meta-types** (what we use here). A meta-type recurs across regions,
  so neighbourhoods in different regions can share classes. What is left
  for Level 3 to find is configuration: which types sit next to which.
- **Local types.** A local type only exists in one region. Signatures
  built on local types therefore carry the region map, and the mosaic
  tends to copy it. Worse, neighbourhoods in different regions share no
  classes at all, which saturates the distances (more below).
- **Regions**, or local types summed back to regions with
  `as_mosaic_input(loc, level = "region")`. Use this when the question
  really is about the mosaic of *regions*.

One more argument: `normalise = FALSE` (the default) leaves rows as they
are. A row that sums to less than 1 then contributes less to its
neighbours’ signatures. Set `normalise = TRUE` only if you want every
unit to count equally.

## What a signature is

Everything at Level 3 is built on the *signature* of a unit. The idea is
simple. Draw a window around the focal unit $`f`$. Look at every edge of
the graph that lies inside that window. Count which pairs of classes
those edges connect. The signature is the share of each class pair.

With fuzzy memberships, an edge between units $`u`$ and $`v`$ does not
belong to one pair only. It contributes to the pair $`(a, b)`$ in
proportion to how likely the two ends are to be $`a`$ and $`b`$:

``` math
m_e(a, b) =
\begin{cases}
p_{ua}\,p_{vb} + p_{ub}\,p_{va} & a \neq b,\\
p_{ua}\,p_{va} & a = b.
\end{cases}
```

Summing over the edges $`e = (u_e, v_e)`$ in the window $`N(f)`$ gives

``` math
C^{(f)}(a, b) = \sum_{e \in N(f)} w_f(u_e)\, w_f(v_e)\, m_e(a, b),
\qquad
s_f(a, b) = \frac{C^{(f)}(a, b)}{\sum_{a \le b} C^{(f)}(a, b)}.
```

The weights $`w_f(u)`$ say how much unit $`u`$ counts for focal $`f`$.
Without a kernel they are 1 for every unit within `k_order` steps and 0
otherwise. The signature $`s_f`$ is a probability distribution over
class pairs, so each row sums to 1.

``` r

sig <- compute_all_signatures(mi, g, k_order = 2, verbose = FALSE)
sig
#> <pulse_signatures>  300 units x 10 class pairs | 4 classes | k_order = 2
#>   kernel = none | exclude_bridges = TRUE | mean neighbourhoods per edge = 7.64
#>   Values: head(x)
head(round(unclass(sig)[, 1:4], 3))
#>      meta1:meta1 meta1:meta2 meta1:meta3 meta1:meta4
#> [1,]           1           0           0           0
#> [2,]           1           0           0           0
#> [3,]           1           0           0           0
#> [4,]           1           0           0           0
#> [5,]           1           0           0           0
#> [6,]           1           0           0           0
```

Three things are worth reading from that printout.

- **The number of columns grows with the square of the class count.**
  $`c`$ classes give $`c(c+1)/2`$ pairs. Pairs that never occur are
  dropped (`drop_zero_cols`). So two signature matrices with different
  `k_order` can have different columns.
- **`mean neighbourhoods per edge`** says how many windows each edge
  falls into on average. With $`B_{ef} = w_f(u_e)\,w_f(v_e)`$, it is
  ``` math
  \bar m = \frac{\sum_{e,f} B_{ef}}{\#\{e : \sum_f B_{ef} > 0\}}.
  ```
  Windows overlap, so each edge is counted $`\bar m`$ times across all
  signatures. We come back to this when we talk about how confident the
  memberships are.
- **`NA` rows** are units whose window holds no edge. With
  `exclude_bridges = TRUE` (the default), windows never cross the bridge
  edges that
  [`build_network()`](https://jonjup.github.io/pulseR/reference/build_network.md)
  adds between islands. A unit joined to the rest only by a bridge
  therefore gets an `NA` signature and is left out of the fit.
  `mos$valid` maps the fitted rows back to the units.

One practical trap: the default model needs the `"totals"` attribute
that
[`compute_all_signatures()`](https://jonjup.github.io/pulseR/reference/compute_all_signatures.md)
attaches. Subsetting or [`rbind()`](https://rdrr.io/r/base/cbind.html)
drops it. If you want to filter signatures, refit from the full matrix
instead.

## `k_order`: how big is a neighbourhood?

`k_order` is the number of graph steps from the focal unit to the edge
of its window. It sets the scale of the landscape you describe, and it
is bounded on both sides.

- **Too small**, and each window holds only a handful of edges.
  Signatures get noisy, and many class pairs show up in one window only.
- **Too large**, and every window starts to look like the study area as
  a whole. The signatures all converge, and the clustering returns a few
  huge blobs.

[`check_k_order()`](https://jonjup.github.io/pulseR/reference/check_k_order.md)
refits across several orders and reports a diagnostic for each end.

``` r

chk <- check_k_order(mi, g, k_order = 1:4, n_mosaic_types = 2:4, seed = 1,
                     verbose = FALSE)
#> 57% of signature pairs share almost no class pair. The DMM does not fit on this distance, but each window carries little information, so expect diffuse memberships. smooth_signatures(), region-level input or a larger k_order sharpens them.
#> Warning: Selected k is the largest candidate. Overlapping neighbourhoods count
#> each edge many times, which inflates the DMM likelihood and pushes ICL upward.
#> Extend `n_mosaic_types`, and rerun with dmm_control = list(temperature = 0.25)
#> to see whether the selected count moves.
#> 44% of signature pairs share almost no class pair. The DMM does not fit on this distance, but each window carries little information, so expect diffuse memberships. smooth_signatures(), region-level input or a larger k_order sharpens them.
#> 32% of signature pairs share almost no class pair. The DMM does not fit on this distance, but each window carries little information, so expect diffuse memberships. smooth_signatures(), region-level input or a larger k_order sharpens them.
subset(chk, n_mosaic_types == 3,
       select = c("k_order", "R2_JS", "SAT", "contrast"))
#>    k_order     R2_JS       SAT    contrast
#> 2        1 0.7326252 0.5694983 0.011673728
#> 5        2 0.1550915 0.4394426 0.006319693
#> 8        3 0.2004860 0.3161204 0.004061777
#> 11       4 0.0268299 0.2091862 0.002917251
```

Let’s go through the three columns.

**`SAT`** catches the “too small” end. It is the share of signature
pairs that are as different as they can possibly be (details in the
saturation section below).

**`contrast`** catches the “too large” end. For each unit it compares
the signature with the mean signature of its graph neighbours
$`\mathcal{N}(i)`$:

``` math
\text{contrast}_i = \frac{1}{|\mathcal{C}|} \sum_{j \in \mathcal{C}} \left| s_{ij} - \frac{1}{|\mathcal{N}(i)|} \sum_{i' \in \mathcal{N}(i)} s_{i'j} \right|,
```

where $`\mathcal{C}`$ is the set of class pairs. The table shows the
mean over all units. Contrast falls toward zero as windows overlap more
and more. Near zero everywhere is fine if the landscape really consists
of large, uniform mosaics. If contrast is sizeable but the clustering
still returns big blobs, the windows have smoothed real structure away.

**`R2_JS`** says how much of the variation among signatures the mosaic
types explain. It uses the Jensen-Shannon decomposition. With $`H`$ the
Shannon entropy, $`n_k = \sum_i u_{ik}`$ the size of type $`k`$,
$`\bar s_k`$ its membership-weighted mean signature and $`\bar s`$ the
overall mean signature,

``` math
B = H(\bar s) - \sum_k \frac{n_k}{N} H(\bar s_k),
\qquad
W = \sum_k \frac{n_k}{N} H(\bar s_k) - \frac{1}{N}\sum_i H(s_i),
\qquad
R^2_{JS} = \frac{B}{B + W}.
```

$`B`$ is the spread between types and $`W`$ the spread within types.
`CH_JS` in the full table is the matching pseudo-F,
$`\frac{B/(K-1)}{W/(N-K)}`$. $`R^2_{JS}`$ rises with the number of
types, and often with `k_order` too, because signatures get smoother. So
read it with `SAT` and `contrast` in mind.

Don’t compare `score` across orders. It ranks the candidate type counts
within one order, so it picks the number of types for that order and
nothing else That is why
[`check_k_order()`](https://jonjup.github.io/pulseR/reference/check_k_order.md)
does not pick an order for you. Compare orders at a fixed number of
types, as we did above. Then take the smallest order with acceptable
`SAT` whose window matches the scale of the patterns you care about.

`attr(chk, "by_order")` has one row per order at its own selected number
of types.

## Kernels and `sigma`: should close neighbors count more?

So far every unit inside the window counted the same. That means a unit
within three steps counts as much as one right next to the focal one but
a unit four steps away contributes nothing. We can soften this hard edge
by using a kernel which weights neighbors by their distance $`d`$ from
the focal unit.

``` math
w^{\text{gaussian}} = \exp\!\left(-\frac{d^2}{2\sigma^2}\right),
\qquad
w^{\text{exponential}} = \exp\!\left(-\frac{d}{\sigma}\right),
\qquad
w^{\text{linear}} = \max\!\left(0,\ 1 - \frac{d}{\sigma}\right).
```

The kernel only re-weights units that are already inside the `k_order`
window. It does not make the window bigger. Distances come from the unit
centroids, so we need `coords` in graph vertex order.

``` r

coords <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(net$polygons)))
edge_ends <- igraph::ends(g, igraph::E(g), names = FALSE)
edge_len  <- median(sqrt(rowSums((coords[edge_ends[, 1], ] - coords[edge_ends[, 2], ])^2)))

sig_k0 <- compute_all_signatures(mi, g, k_order = 3, verbose = FALSE)
sig_k1 <- compute_all_signatures(mi, g, k_order = 3, coords = coords,
                                 kernel = "gaussian", sigma = 2 * edge_len,
                                 verbose = FALSE)
c(none     = attr(sig_k0, "edge_multiplicity"),
  gaussian = attr(sig_k1, "edge_multiplicity"))
#>      none  gaussian 
#> 16.460177  8.322399
```

This requires you to pick a bandwidth $`\sigma`$, i.e., the magnitude of
importance decay with distance.

- A number in map units is the most interpretable choice. In our
  example, we use twice the typical distance between neighboring
  centroids. It says plainly how far “the landscape around a unit”
  reaches.
- `"global"` (the default) uses the median distance over all
  focal-neighbor pairs.
- `"adaptive"` uses a separate median for every focal unit. The reach of
  a window then depends on how dense the units are, so two signatures
  can differ just because units are smaller in one place, which might be
  desired depending on your interests.

You don’t have to use a kernel and the default option is no kernel.

Before you keep a kernel, refit and compare:

``` r

fit_k0 <- get_mosaic_types(sig_k0, 2:5, seed = 1, verbose = FALSE)
#> 32% of signature pairs share almost no class pair. The DMM does not fit on this distance, but each window carries little information, so expect diffuse memberships. smooth_signatures(), region-level input or a larger k_order sharpens them.
fit_k1 <- get_mosaic_types(sig_k1, 2:5, seed = 1, verbose = FALSE)
#> 32% of signature pairs share almost no class pair. The DMM does not fit on this distance, but each window carries little information, so expect diffuse memberships. smooth_signatures(), region-level input or a larger k_order sharpens them.
c(k_none = fit_k0$n_mosaic_types, k_gaussian = fit_k1$n_mosaic_types)
#>     k_none k_gaussian 
#>          2          2
table(none = fit_k0$hard_labels, gaussian = fit_k1$hard_labels)
#>     gaussian
#> none   1   2
#>    1 165   3
#>    2   0 132
```

The type numbers are arbitrary between fits. So look for a one-to-one
pattern in the table, not for a diagonal.

## Saturation: when every neighbourhood looks different from every other

To compare two signatures, pulseR uses the Jensen-Shannon distance by
default:

``` math
d_{JS}(s, t) = \sqrt{H\!\left(\tfrac{s + t}{2}\right) - \tfrac{1}{2}\left[H(s) + H(t)\right]}.
```

It is 0 for identical signatures and reaches its ceiling,
$`\sqrt{\log 2}`$, when the two share no class pair at all.

And that ceiling is the problem. Jensen-Shannon, like every bin-wise
distance, treats class pairs as unrelated labels. “Type 3 next to type
4” is just as different from “type 3 next to type 3” as “type 3 next to
type 40” is. With many classes and small windows, most pairs of windows
have no class pair in common. Then almost every distance sits at the
ceiling, and any partition of them is close to arbitrary.

*Saturation* measures how bad this is. It is the share of signature
pairs within 5% of the ceiling:

``` math
\mathrm{SAT} = \frac{\#\{(i, j) : d_{ij} \ge 0.95\, d_{\max}\}}{\binom{N}{2}}.
```

It is printed with `mos`, stored in `mos$validity$SAT`, and you can
compute it yourself:

``` r

d <- compute_signature_distance(sig, method = "js")
check_signature_saturation(d, method = "js")
#> [1] 0.4394426
```

With the default model (DMM, see below), the distance is only used to
report saturation, on at most 2000 rows. The fit itself works on the
pair counts. So read saturation as a warning about how much the
signatures can tell apart, and compare the fit with the remedies below.

There are three remedies, in order of preference:

1.  **Fewer classes.** Fewer meta-types, or
    `as_mosaic_input(loc, level = "region")`.
2.  **A wider window.** Raise `k_order`. More edges per window means
    more shared pairs.
3.  **Smooth the signatures** over a class-similarity matrix.

### `smooth_signatures()`

Smoothing fixes the “unrelated labels” problem at its source. If types 3
and 4 are alike, “type 3 next to type 4” should count as partly the same
as “type 3 next to type 3”.

To do that, we need a similarity $`S_{ab}`$ between classes, in
$`[0, 1]`$ with $`S_{aa} = 1`$. From it we build a similarity between
class *pairs*. An unordered pair can be matched to another in two ways,
so we average both:

``` math
K_{(a,b),(a',b')} = \tfrac{1}{2}\left[S_{aa'}\,S_{bb'} + S_{ab'}\,S_{ba'}\right].
```

The smoothed signature is the old one multiplied by this kernel and
rescaled to sum to 1:

``` math
\tilde s = \frac{s\,K}{\sum s\,K}.
```

This is a linear stand-in for an optimal-transport distance with the
same ground cost, at the price of one matrix product.

We demonstrate it with local types, the case where saturation is worst,
because neighbourhoods in different regions share no classes.

``` r

mi_loc  <- as_mosaic_input(loc)
sig_loc <- compute_all_signatures(mi_loc, g, k_order = 2, verbose = FALSE)

# Local types of one region count as half-similar.
sig_loc_s <- smooth_signatures(sig_loc, region_of = mi_loc$region_of,
                               within_region = 0.5)

sat <- function(s) check_signature_saturation(compute_signature_distance(s, "js"), "js")
c(local_types = sat(sig_loc), smoothed = sat(sig_loc_s))
#> local_types    smoothed 
#>   0.6602453   0.4546042
```

We see that this reduced the saturation but it is by no means a
cure-all. In this example the saturation after smoothing is still
considerable.

With `region_of`, two local types from the same region get similarity
`within_region`, and types from different regions get 0.

For meta-types and bare matrices, `region_of` is all `NA`, and
`smooth_signatures(region_of = )` stops with an error. Pass
`class_similarity` instead.

Note that smoothing changes what a signature means. The rows still sum
to 1 and the model still fits, but the pseudo-counts behind them are no
longer edge counts. So report that you smoothed, and with which
similarity.

## Arrangement: `compute_configuration()`

Back to the two valleys from the start. Both have the same types in the
same shares. The only difference is the arrangement: one block of
wetland versus many scattered patches.

Can signatures see that? Only partly. A unit deep inside a block of
wetland sees only wetland in its window. Its signature says “pure
wetland:wetland”. A unit inside a block of meadow says “pure
meadow:meadow”. So the patchy valley does not show up as one mosaic
type, but splits into “inside a wetland block” and “inside a meadow
block”.

[`compute_configuration()`](https://jonjup.github.io/pulseR/reference/compute_configuration.md)
adds a second channel that measures arrangement without looking at the
type labels. For each unit and graph lag $`d`$, it asks how often units
$`d`$ steps apart share a type, compared with what the mix of types
alone would give.

Memberships are first scaled to unit length,
$`\tilde p_u = p_u / \lVert p_u \rVert`$. The similarity of two units is
then the cosine $`\tilde p_u \cdot \tilde p_v`$: 1 for two identical
crisp units, 0 for two different ones. Over the window, $`q_d`$ is the
mean similarity of all unit pairs exactly $`d`$ steps apart. If the same
units were arranged at random, the expected similarity would be

``` math
e = \lVert \bar p \rVert^2,
```

with $`\bar p`$ the mean of the scaled memberships over a wider
reference window of order `k_reference`. For crisp input this is just
$`\sum_c \bar p_c^2`$. The feature compares the two:

``` math
\kappa_d = \frac{q_d - e}{\max(1 - e,\ \kappa_{floor})}.
```

$`\kappa_d = 0`$ means random arrangement, positive means clumped, and
negative means alternating. Nothing in this depends on which type is
which. A block of type 1 and a block of type 3 give the same value.

Let’s build a landscape that has exactly this problem. Three types in
equal shares everywhere: in 8 × 8 blocks on the left, randomly mixed on
the right.

``` r

n  <- 32
gl <- igraph::make_lattice(c(n, n))
xy <- as.matrix(expand.grid(x = 1:n, y = 1:n))
N  <- nrow(xy)
zone <- 1L + (xy[, 1] > n / 2)                       # 1 = patchy, 2 = mixed

set.seed(1)
blk_x <- (xy[, 1] - 1) %/% 8
blk_y <- (xy[, 2] - 1) %/% 8
key   <- paste(blk_x, blk_y)
btype <- setNames(sample(rep_len(1:3, length(unique(key)))), unique(key))
lab   <- ifelse(zone == 1L, btype[key], sample(rep_len(1:3, N)))
P <- matrix(0, N, 3); P[cbind(seq_len(N), lab)] <- 1
```

First, signatures only:

``` r

sig_a <- compute_all_signatures(P, gl, k_order = 2, verbose = FALSE)
m0 <- suppressWarnings(get_mosaic_types(sig_a, 2, seed = 1, verbose = FALSE,
                                        dmm_control = list(n_start = 3)))
```

Now with the configuration channel:

``` r

cf <- compute_configuration(P, gl, k_order = 2, lags = 1:2, k_reference = 8,
                            verbose = FALSE)
cf
#> <pulse_configuration>  1024 units x 2 features | k_order = 2 | k_reference = 8 | smooth_k = 0
#>   kappa lags: 1, 2 | anisotropy lags: none | kappa_floor = 0.05
#>   column means: kappa_lag1 = 0.427 | kappa_lag2 = 0.367 
#>   Values: head(x)
tapply(cf[, "kappa_lag1"], zone, mean, na.rm = TRUE)    # high in zone 1, near 0 in zone 2
#>           1           2 
#> 0.846691455 0.006542214

m1 <- suppressWarnings(get_mosaic_types(sig_a, 2, seed = 1, verbose = FALSE,
                                        dmm_control = list(n_start = 3),
                                        configuration = cf))
m1$configuration$features
#> [1] "kappa_lag1" "kappa_lag2"
```

How well does each find the two zones?

``` r

truth <- data.frame(ID = seq_len(N), zone = zone)
ami <- function(m) {
  a <- crosswalk_types(m, truth, "zone", units = seq_len(N))$agreement
  a$crisp[a$index == "AMI"]
}
c(composition_only = ami(m0), with_configuration = ami(m1))
#>   composition_only with_configuration 
#>          0.0000000          0.8908206
```

And on a map:

``` r

cols <- palette.colors(4, "Okabe-Ito")[2:4]
draw <- function(v, main, pal = cols)
  image(1:n, 1:n, matrix(v, n, n), col = pal[seq_len(max(v, na.rm = TRUE))],
        axes = FALSE, xlab = "", ylab = "", main = main)
op <- par(mfrow = c(1, 3), mar = c(0.5, 0.5, 2, 0.5))
draw(lab, "Input types")
draw(m0$hard_labels, "Composition only", pal = cols[1:2])
draw(m1$hard_labels, "With configuration", pal = cols[1:2])
```

![](mosaic-types_files/figure-html/arrangement-plot-1.png)

``` r

par(op)
```

### The settings

Configuration has a few more knobs than signatures. Here is what each
one does.

- **`k_order`** of
  [`compute_configuration()`](https://jonjup.github.io/pulseR/reference/compute_configuration.md)
  is the window the features are summed over. Make it at least as wide
  as the largest lag, and wide enough to hold a few patches.
- **`k_reference`** (default `2 * k_order`) is the wider window that
  defines $`e`$. Make it wider than the largest patch. Deep inside a
  patch the focal window holds one type only, so its own mix would
  predict “all pairs alike” and hide the clumping. The cost grows with
  the window size.
- **`lags`** (default `1:3`) describe grain. $`\kappa_d`$ stays high
  across lags in coarse patches and drops quickly in fine ones.
- **`smooth_k`** (default 0) replaces each feature by its mean over an
  order-`smooth_k` neighbourhood. Interior and edge units of one zone
  then share a value. The price is zone boundaries blurred by about
  `smooth_k` steps, so keep it below half the zone width.
- **`anisotropy_lags`** (default none, needs `coords`) adds a feature
  for stripes and bands. For every pair at lag $`d`$ it takes the
  bearing $`\theta_{uv}`$ between the centroids, doubled so that
  opposite directions count as the same axis: \$\$a_d =
  \frac{\left\|\sum (s\_{uv} - q_d)\\ e^{2i\theta\_{uv}}\right\|}{n_d
  \max(1 - e,\\ \kappa\_{floor}})}.\$\$ $`s_{uv}`$ is the pair
  similarity and $`n_d`$ the number of pairs. Subtracting $`q_d`$
  removes the graph’s own directional bias. $`a_d`$ is close to 0 for
  round patches and for random mixing, and large for bands, whatever
  their direction. Use lags up to about the band width.

And don’t forget the signature `k_order`: it should be wider than the
patches, so that composition describes the zone rather than one patch.

### How strongly does it act?

With configuration, each mosaic type $`k`$ gets a mean $`\mu_k`$ and a
variance $`\sigma^2_k`$ for every feature. A unit’s evidence for type
$`k`$ then has two parts, the composition and the arrangement:

``` math
\tau \log \mathrm{DM}(x_i \mid \alpha_k) \;+\; \omega \log \mathcal{N}\!\left(y_i \mid \mu_k, \mathrm{diag}(\sigma^2_k)\right) \;+\; \log \pi_k.
```

$`y_i`$ are the configuration features of unit $`i`$. The first term and
$`\tau`$ are explained in the next section. $`\omega`$ is `conf_weight`
in `dmm_control`, with a default of 0.1. In the package’s planted
landscapes, 0.1 recovered both arrangement-only and composition-only
zones. From about 0.3 on, the channel started to split zones on noise.
So change it only if you test the new value on a landscape like the one
above.

### Limits

- Works only with DMM. `configuration` with `method = "pam"` returns an
  error.
- No `temperature = "calibrate"` with `configuration`. Use `"auto"` or a
  number.
- Rows with `NA` features are dropped, just like `NA` signatures.
- Report `mos$configuration`. The per-type means and variances describe
  the arrangement.

## DMM or PAM: how the mosaic types are found

We now have one signature per unit. How do we turn them into types?
pulseR offers two routes, and they differ most in what the memberships
mean.

### DMM: a model for counts

`method = "dmm"` (the default) is a Dirichlet-multinomial mixture
(Holmes et al. 2012). It works on counts, not on shares. So each
signature is first turned back into pseudo-counts,
$`x_i = s_i \cdot T_i`$, where $`T_i`$ is the total edge weight in the
window (the `"totals"` attribute).

Each mosaic type $`k`$ has a vector of concentrations $`\alpha_k`$ over
the class pairs, with $`A_k = \sum_j \alpha_{kj}`$. The probability of
seeing the counts $`x_i`$, with $`n_i = \sum_j x_{ij}`$, under type
$`k`$ is

``` math
\mathrm{DM}(x_i \mid \alpha_k) =
\frac{n_i!}{\prod_j x_{ij}!}\,
\frac{\Gamma(A_k)}{\Gamma(n_i + A_k)}
\prod_j \frac{\Gamma(x_{ij} + \alpha_{kj})}{\Gamma(\alpha_{kj})}.
```

Compared with a plain multinomial, this allows windows of one type to
vary more than pure sampling noise would give. The mixture weights
$`\pi_k`$ and the $`\alpha_k`$ are fitted by EM.

The memberships are posterior probabilities of each type, *tempered*:

``` math
u_{ik} = \frac{\pi_k\, \mathrm{DM}(x_i \mid \alpha_k)^{\tau}}{\sum_{k'} \pi_{k'}\, \mathrm{DM}(x_i \mid \alpha_{k'})^{\tau}}.
```

Why the $`\tau`$? Remember that windows overlap, and each edge is
counted about $`\bar m`$ times across all signatures. Without a
correction, the model believes it has seen $`\bar m`$ times more data
than it has, and the memberships come out far too confident. The
default, `temperature = "auto"`, sets $`\tau = \min(1, 1/\bar m)`$,
which undoes that overcounting. $`\alpha`$ and $`\pi`$ are always fitted
untempered; $`\tau`$ only acts afterwards.
`vignette("reading-memberships")` goes into this in detail, including
`temperature = "calibrate"`.

The number of types is chosen by ICL, with the same $`\tau`$:

``` math
\mathrm{BIC} = -2\,\tau\,\ell + \nu \log N,
\qquad
\mathrm{ICL} = \mathrm{BIC} - 2 \sum_{i,k} u_{ik} \log u_{ik}.
```

$`\ell`$ is the log-likelihood and $`\nu`$ the number of free
parameters, $`K C + K - 1`$ for $`C`$ class pairs. (When the data show
no overdispersion, the fit collapses to a plain multinomial mixture and
$`\nu`$ drops to $`K(C-1) + K - 1`$.) ICL adds a penalty for fuzzy
memberships, so it prefers types that are clearly separated. **Lower is
better** for both.

### PAM: a partition of distances

`method = "pam"` takes a different road. It computes the distances
between all signatures, picks $`K`$ representative units (medoids), and
assigns every unit to its closest medoid. The memberships come from the
distances $`d_{ik}`$ to the medoids:

``` math
u_{ik} = \frac{d_{ik}^{-2/(m-1)}}{\sum_{k'} d_{ik'}^{-2/(m-1)}},
```

where $`m`$ is `fuzziness` (default 2). The number of types is chosen by
a Borda vote over several validity indices.

### Side by side

|  | `"dmm"` | `"pam"` |
|----|----|----|
| Memberships | Posterior type probabilities, tempered for overlapping windows | Distance-based fuzzy degrees that depend on `fuzziness` |
| Selects the type count by | `ICL` (default) or `BIC`, lower is better | `borda` (default), `CH_JS`, `R2_JS`, `GD5`, `FS`, `stability`, silhouettes |
| Uses the distance for | Saturation only (and silhouettes if asked) | Everything |
| Temperature, calibration | Yes | No |
| `configuration` | Yes | No |
| Large N | Fits a sample, assigns the rest by posterior | Fits a sample, assigns by nearest medoid |

Our advice: use DMM unless you need a distance-based result. The reason
is the memberships. Look at the PAM formula again: $`m`$ is right there
in the exponent. A PAM membership changes with `fuzziness`, and
`fuzziness` is a setting, not a property of the landscape. Let’s check:

``` r

mos_dmm <- get_mosaic_types(sig, 2:5, seed = 1, verbose = FALSE)
#> 44% of signature pairs share almost no class pair. The DMM does not fit on this distance, but each window carries little information, so expect diffuse memberships. smooth_signatures(), region-level input or a larger k_order sharpens them.
mos_pam <- get_mosaic_types(sig, 2:5, method = "pam", seed = 1, verbose = FALSE)
#> Warning: 44% of signature pairs sit at the js ceiling. Signatures barely
#> overlap, so any partition of them is close to arbitrary. Smooth with
#> smooth_signatures(), aggregate to region level, or raise k.
c(dmm = mos_dmm$n_mosaic_types, pam = mos_pam$n_mosaic_types)
#> dmm pam 
#>   2   2
table(dmm = mos_dmm$hard_labels, pam = mos_pam$hard_labels)
#>    pam
#> dmm   1   2
#>   1  27  90
#>   2 181   2

top <- function(m) mean(apply(m$memberships, 1, max))
pam_15 <- get_mosaic_types(sig, mos_pam$n_mosaic_types, method = "pam", fuzziness = 1.5,
                           seed = 1, verbose = FALSE)
#> Warning: 44% of signature pairs sit at the js ceiling. Signatures barely
#> overlap, so any partition of them is close to arbitrary. Smooth with
#> smooth_signatures(), aggregate to region level, or raise k.
pam_30 <- get_mosaic_types(sig, mos_pam$n_mosaic_types, method = "pam", fuzziness = 3,
                           seed = 1, verbose = FALSE)
#> Warning: 44% of signature pairs sit at the js ceiling. Signatures barely
#> overlap, so any partition of them is close to arbitrary. Smooth with
#> smooth_signatures(), aggregate to region level, or raise k.
c(pam_1.5 = top(pam_15), pam_2 = top(mos_pam), pam_3 = top(pam_30))
#>   pam_1.5     pam_2     pam_3 
#> 0.9303671 0.8988645 0.8581516
```

Same partition, same medoids, but the mean highest membership moves with
`fuzziness`. The hard labels barely change. Whichever method you use,
the number to report is the margin, not the raw membership
(`vignette("reading-memberships")`).

Two more things:

- **`crisp = TRUE`** only hardens the memberships that are returned.
  With DMM, the number of types is still chosen on the soft fit.
- **PAM’s `STAB`** refits on 80% subsamples of the same distance matrix.
  It says how sensitive PAM is to the sample, not whether new data would
  give the same types.

## Putting it together

If you are setting up Level 3 for a new data set, this order saves time:

1.  **Pick the input level.** Meta-types, unless you really want the
    mosaic of regions.
2.  **Check `k_order`** with
    [`check_k_order()`](https://jonjup.github.io/pulseR/reference/check_k_order.md)
    at a fixed number of types. Take the smallest order with `SAT` under
    0.3 and a window that matches the scale you care about.
3.  **Leave the kernel off** until hard window edges cause visible
    steps. If you add one, fix `sigma` in map units.
4.  **Check saturation.** If it is above 0.3 at a sensible order, reduce
    the number of classes or smooth.
5.  **Choose the number of types** with ICL, and look at the whole
    `validity` table, not only `n_mosaic_types`.
6.  **Add `configuration`** only when arrangement is part of your
    question. And test the settings on a landscape where you know the
    answer.

## What to report

Level 3 has enough settings that a reader cannot reproduce your mosaic
map without them. Here is where to find each one:

| Setting | Where it is |
|----|----|
| Input level and number of classes | `mi$level`, `ncol(mi$P)` |
| `k_order`, kernel, `sigma`, `exclude_bridges` | `sig` (printed) |
| Saturation | `mos$validity$SAT` |
| Smoothing and the similarity used | Your code |
| Method, selection metric, number of types | `mos$method`, `mos$n_mosaic_types`, `mos$validity` |
| Temperature (DMM) or `fuzziness` (PAM) | `mos$dmm_control$temperature`, your call |
| Configuration settings | `attr(cf, "lags")`, `attr(cf, "k_order")`, `mos$configuration` |

## References

Holmes, I., Harris, K. & Quince, C. (2012). Dirichlet multinomial
mixtures: generative models for microbial metagenomics. *PLoS ONE*, 7,
e30126.
