# Reading memberships and uncertainty

Every level (region, local, mosaic) of pulseR gives each unit a hard and
a soft label. The soft label is a row of numbers between 0 and 1 that
sum to 1 (except for the regional cohesion label). It is can be tempting
to read the soft memberships as probabilities: “This unit is in region 2
with probability 0.83.” However, a pulseR membership is not the
probability that a unit’s label is right. If you report a membership as
a probability, readers are likely to treat it as an error rate for your
map. Still, the memberships are useful. They tell you where your
typology is firm and where it is shaky, which can be a most interesting
part of your map.

This vignette goes level by level: what each number is, what it is not,
and how to read the plots built on it. Here is the summary up front:

| Level | Slot | What the number is | Rows sum to 1 | It is not |
|----|----|----|----|----|
| 1 | `reg$memberships` ($`\Pi`$) | Share of a unit’s ensemble piece-mates that fall in each consensus region, averaged over trees | Yes | The probability that the label is right |
| 1 | `reg$fit$cohesion` | Mean co-association of a unit with the members of each region | No | A membership. Do not normalise it |
| 1 | `reg$fit$margin` | Best minus second-best $`\Pi`$ | No | A p-value or a probability |
| 2 | `loc$weighted`, `loc$memberships` | Region membership × within-region type probability | Yes (`memberships`) | A statement about the region, which local types never change |
| 3 | `mos$memberships` | Tempered posterior of a Dirichlet-multinomial mixture: “which type, and how confidently” | Yes | A calibrated probability for the data. Neighbouring windows overlap |

## The example landscape

So we simulated a 60 × 40 grid of 1 km cells, with the same three levels
of structure as `pulse_grid`, but blurred:

- **Three regions in `temp`, without sharp edges.** The two boundaries
  are wavy lines, and `temp` does not jump across them. It ramps up over
  about ten cells, so there is a broad transition zone between
  neighbouring regions. Each region is only about twenty cells wide, so
  much of the map is transition. On top of that comes noise.
- **Two local types in `prec`, in small patches.** Each 2 × 2 block of
  cells is one type. The two types overlap in `prec`, so some cells look
  like the other type.
- **Different type shares per region.** Type 2 covers about 20%, 50% and
  80% of the three regions, from west to east. That gives Level 3
  something to find.

``` r

nx <- 60; ny <- 40
make_blurry <- function(nx, ny, ramp = 2.5, seed = 1) {
  set.seed(seed)
  bb    <- sf::st_bbox(c(xmin = 0, ymin = 0, xmax = nx * 1000, ymax = ny * 1000),
                       crs = sf::st_crs(3035))
  cells <- sf::st_make_grid(sf::st_as_sfc(bb), n = c(nx, ny))
  xy    <- sf::st_coordinates(sf::st_centroid(cells)) / 1000
  x <- xy[, 1]; y <- xy[, 2]

  # Level 1: two wavy boundaries; temp ramps across each over a few cells.
  wave <- 0.07 * nx * sin(2 * pi * y / ny)
  b1 <- nx / 3     + wave
  b2 <- 2 * nx / 3 - wave
  temp   <- 4 + 4 * plogis((x - b1) / ramp) + 4 * plogis((x - b2) / ramp) +
            rnorm(length(x), sd = 1)
  region <- 1L + (x > b1) + (x > b2)

  # Level 2: two local types in 2 x 2 blocks, shares 20 / 50 / 80% by region.
  block  <- paste((x - 0.5) %/% 2, (y - 0.5) %/% 2)
  b_reg  <- tapply(region, block, function(r) r[1])
  b_type <- setNames(1L + (runif(length(b_reg)) < c(0.2, 0.5, 0.8)[b_reg]),
                     names(b_reg))
  local  <- unname(b_type[block])
  prec   <- c(600, 800)[local] + rnorm(length(x), sd = 80)

  sf::st_sf(ID = seq_along(x), temp = temp, prec = prec,
            true_region = region, true_local = local, geometry = cells)
}
land <- make_blurry(nx, ny)
```

Here is what that looks like. The left map is the predictor that carries
the regions; the right one shows the true local types.

![Two maps of the simulated grid. Left: temperature rises from west to
east in three steps with blurred, wavy boundaries. Right: true local
types in small 2 by 2 blocks, with type 2 becoming more common from west
to east.](reading-memberships_files/figure-html/landscape-map-1.png)

Now the usual pipeline, from regions down to mosaic types:

``` r

library(pulseR)
net <- build_network(land, verbose = FALSE)
g   <- add_edge_weight(net, variables = c("temp", "prec"), verbose = FALSE)
reg <- get_regions(g, final_regions = 3, N_tree = 100, seed = 1, verbose = FALSE)
loc <- get_local_types(land, regions = reg, units = g,
                       variables = c("temp", "prec"), n_local_types = 1:4)
met <- get_meta_types(loc, n_meta_types = 2:min(4, nrow(loc$key) - 1), seed = 1)
sig <- compute_all_signatures(as_mosaic_input(loc), g, k_order = 2, verbose = FALSE)
mos <- get_mosaic_types(sig, n_mosaic_types = 2:5, seed = 1, verbose = FALSE)
#> 48% of signature pairs share almost no class pair. The DMM does not fit on this distance, but each window carries little information, so expect diffuse memberships. smooth_signatures(), region-level input or a larger k_order sharpens them.
```

## Level 1: composition ($`\Pi`$), cohesion, and margin

### What $`\Pi`$ is

Level 1 builds many spanning trees and cuts each one into pieces. Then
it finds one consensus partition of the ensemble of trees. The question
at this level is: how firmly does each unit belong to its region?

To answer this, consider one tree. Look at the units that ended up in
the same piece as unit $`i`$. We will call them its *piece-mates*. Which
consensus regions did they end up in? We compute the share in each
region, then average over all trees:

``` math
\Pi_{ik} = \frac{1}{M_i} \sum_t
\frac{\#\{\text{piece-mates of } i \text{ in region } k\}}
     {\#\{\text{piece-mates of } i\}}.
```

$`M_i`$ is the number of trees in which $`i`$ had at least one
piece-mate. Rows sum to 1, and there is no tuning parameter. A unit
whose pieces fall half into each of two regions gets 0.5 and 0.5,
whatever the size of the regions.

``` r

head(round(reg$memberships, 2))
#>      [,1] [,2] [,3]
#> [1,] 0.98    0 0.02
#> [2,] 0.98    0 0.02
#> [3,] 0.98    0 0.02
#> [4,] 0.98    0 0.02
#> [5,] 0.98    0 0.02
#> [6,] 0.98    0 0.02
range(rowSums(reg$memberships))
#> [1] 1 1
```

So $`\Pi`$ describes where the ensemble puts a unit. A unit in the core
of a region always has its piece-mates in that region, so its $`\Pi`$ is
close to 1. A unit in a transition zone has piece-mates on one side in
some trees and on the other side in others.

A few units can have no piece-mate in any tree ($`M_i = 0`$). Their row
is filled in from their graph neighbors (`reg$fit$pi_support == 0`), so
treat those as interpolated.

Three summaries are read off each row. With $`h_i`$ the hard label of
unit $`i`$ and $`\Pi_{i(1)} \ge \Pi_{i(2)}`$ the two largest entries:

``` math
\text{certainty}_i = \Pi_{i h_i},
\qquad
\text{margin}_i = \Pi_{i(1)} - \Pi_{i(2)},
\qquad
\text{entropy}_i = -\frac{1}{\log k}\sum_k \Pi_{ik}\log \Pi_{ik}.
```

The entropy is divided by $`\log k`$, so it runs from 0 (all in one
region) to 1 (spread evenly over all $`k`$). One small surprise: the
hard label comes from the consensus, and is then repaired so every
region stays contiguous. So the certainty is not guaranteed to be the
largest entry of the row. It is possible that a unit’s own region has a
slightly smaller $`\Pi`$ than its neighbour.

### Cohesion

pulseR also returns a second Level 1 quantity, *cohesion*.

Let $`c_{im}`$ be the share of trees in which units $`i`$ and $`m`$ end
up in the same piece. The cohesion of unit $`i`$ to region $`j`$ is the
mean of that over the members $`C_j`$ of the region:

``` math
A_{ij} = \frac{1}{|C_j \setminus \{i\}|} \sum_{m \in C_j,\, m \ne i} c_{im}.
```

Rows do *not* sum to 1.

``` r

head(round(reg$fit$cohesion, 2), 3)
#>      [,1] [,2] [,3]
#> [1,] 0.75    0 0.03
#> [2,] 0.75    0 0.03
#> [3,] 0.75    0 0.03
range(rowSums(reg$fit$cohesion))
#> [1] 0.1776841 0.8102189
```

Cohesion keeps the absolute level of co-association, so it answers “is
there structure here at all?”, not “which region?”.

There is a catch, though. A piece holds about $`N/R`$ units, where $`R`$
is `regions_per_partition`. In a large region, most members are far away
and rarely share a piece with $`i`$. So cohesion tends to shrink with
increasing region size. This is also why
[`plot_regions()`](https://jonjup.github.io/pulseR/reference/plot_regions.md)
fades by $`\Pi`$-based certainty by default, and why
`get_local_types(weights = "memberships")` is the default.

### The margin and transition zones

The margin is the highest $`\Pi`$ minus the second highest. It is close
to 0 where a unit sits between two regions, and close to 1 where one
region clearly wins. A simple summary of a whole map is the share of
*transitional* units, those with a margin of at most some threshold
$`\theta`$:

``` math
\text{share}_\theta = \frac{1}{N}\sum_i \mathbf{1}[\text{margin}_i \le \theta].
```

``` r

summary(reg$fit$margin)
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#> 0.001759 0.679101 0.929355 0.783478 0.963047 0.994591
mean(reg$fit$margin <= 0.25)   # share of units that count as transitional
#> [1] 0.07291667
```

Why is the margin better than the certainty for comparisons? Because of
their floors. A row of $`k`$ memberships that sum to 1 always has a
largest entry of at least $`1/k`$. So certainty can never go below
$`1/k`$, and that floor moves with $`k`$. The margin, on the other hand,
can be 0 at any $`k`$. That makes it the quantity to compare across
levels and across fits.

[`plot_regions()`](https://jonjup.github.io/pulseR/reference/plot_regions.md)
maps both. `"map"` fades each region’s colour toward grey as certainty
falls. `"transition"` shows only the units that are within `margin` of a
second region.

``` r

plot_regions(reg, "map", geom = net$polygons)
```

![](reading-memberships_files/figure-html/transition-1.png)

``` r

plot_regions(reg, "transition", geom = net$polygons, margin = 0.25)
```

![](reading-memberships_files/figure-html/transition-2.png)

Compare these with the `temp` map above. The transition zones follow the
wavy shape of the boundaries and are most pronounced in the center of
the lower half, where the intermediate temp values only have a narrower
x-range than in the upper half. To fade by the margin instead, which
brings out the boundaries even more, use

``` r

plot_regions(reg, "confidence", geom = net$polygons, confidence = "margin")
```

![](reading-memberships_files/figure-html/plotConfidece-1.png)

## Level 2: Membership to local types

Each local type exists mostly inside one region. So its membership has
to answer two questions at once: is the unit in this region, and if so,
which type within the region is it? pulseR multiplies the two answers:

``` math
\text{membership of local type } g \text{ of region } r
  = \underbrace{w_{ir}}_{\text{Level 1: } \Pi_{ir}} \times
    \underbrace{z_{irg}}_{\text{within-region type probability}}.
```

$`w_{ir}`$ is the Level 1 membership. $`z_{irg}`$ comes from a Gaussian
mixture fitted inside region $`r`$, with mixing weights $`\pi_{rg}`$,
means $`\mu_{rg}`$ and covariances $`\Sigma_{rg}`$, where every unit is
weighted by $`w_{ir}`$:

``` math
z_{irg} = \frac{\pi_{rg}\, \varphi(x_i \mid \mu_{rg}, \Sigma_{rg})}{\sum_{g'} \pi_{rg'}\, \varphi(x_i \mid \mu_{rg'}, \Sigma_{rg'})}.
```

So $`z`$ is conditional on two things: that the unit is in the region,
and that the mixture describes the region well.

The products $`w_{ir} z_{irg}`$ are returned as `loc$weighted`.
`loc$memberships` is the same matrix, divided by its row sums so each
row sums to 1.

In our landscape both factors carry uncertainty. $`w`$ is low in the
transition zones. $`z`$ is low for cells whose `prec` falls between the
two local types, and those are spread all over the map. So a unit can
have a very clear local type and still a low joint membership because it
sits on a regional boundary, or the other way round. Let’s see how often
that happens.

``` r

pi_own <- reg$memberships[cbind(seq_len(nrow(reg$memberships)), loc$region_labels)]
joint  <- loc$certainty                       # w * z at the assigned local type
within <- joint / pi_own                      # about z: ignores Level 1
edge   <- pi_own < 0.7
rbind(boundary_units = c(n = sum(edge), within = mean(within[edge]), joint = mean(joint[edge])),
      other_units    = c(n = sum(!edge), within = mean(within[!edge]), joint = mean(joint[!edge])))
#>                   n    within     joint
#> boundary_units  321 0.8541303 0.4271403
#> other_units    2079 0.7741669 0.7165877
```

So there are two quantities, and they have two different uses:

- **The within-region probability $`z`$**
  ([`plot_certainty()`](https://jonjup.github.io/pulseR/reference/plot_certainty.md)
  for local types, `plot_local_types(confidence = "own")`) says how well
  the mixture separates the types inside the region, *given* the region.
- **The joint membership $`wz`$** (`confidence = "joint"`) includes the
  uncertainty about the region too. Use it for any figure that stands on
  its own.

``` r

plot_local_types(loc, confidence = "own", geom = net$polygons)
```

![](reading-memberships_files/figure-html/unnamed-chunk-1-1.png)

``` r

plot_local_types(loc, confidence = "joint", geom = net$polygons)
```

![](reading-memberships_files/figure-html/unnamed-chunk-1-2.png)

Meta-types
([`get_meta_types()`](https://jonjup.github.io/pulseR/reference/get_meta_types.md))
just add up local-type columns, so `met$memberships` sums to 1 exactly
and carries both factors along.

## Level 3: tempered posteriors

Mosaic types describe what surrounds a unit. The default model, a
Dirichlet-multinomial mixture (`method = "dmm"`), gives each unit a
posterior over the types: *which type, and how confidently*. It is not a
mix of types in the sense of “40% this landscape, 60% that one”.

That posterior needs a correction, as each unit’s signature is built
from the edges in a window around it and windows of neighboring units
overlap. Thus, most edges ends up in many signatures. A plain likelihood
counts every edge as fresh evidence each time. On average it counts each
edge $`\bar m`$ times, the mean number of windows per edge. The model
then thinks it has seen far more data than it has, and the posteriors
come out much too sharp.

pulseR corrects this by raising each unit’s evidence to a power
$`\tau`$, the *temperature*:

``` math
u_{ik} = \frac{\pi_k \, \mathrm{DM}(x_i \mid \alpha_k)^{\tau}}{\sum_{k'} \pi_{k'} \, \mathrm{DM}(x_i \mid \alpha_{k'})^{\tau}},
\qquad 0 < \tau \le 1.
```

$`\mathrm{DM}`$ is the Dirichlet-multinomial likelihood, $`\alpha_k`$
the concentrations of type $`k`$ and $`\pi_k`$ its weight (details in
`vignette("mosaic-types")`). At $`\tau = 1`$ this is the ordinary
posterior. As $`\tau \to 0`$, the evidence counts less and less, and
every unit’s memberships drift toward the overall type shares $`\pi`$.

Two things to note. $`\alpha`$ and $`\pi`$ are always estimated
*without* tempering; $`\tau`$ only acts afterwards. And the same
$`\tau`$ also enters model selection, as $`\tau \times`$ log-likelihood
in BIC and ICL.

``` r

attr(sig, "edge_multiplicity")       # mean neighbourhoods per edge
#> [1] 7.874043
mos$dmm_control$temperature          # the tau the memberships use (the "auto" value)
#> [1] 0.1269996
```

`temperature = "auto"` (the default) undoes the overcounting directly:

``` math
\tau_{\text{auto}} = \min\!\left(1, \frac{1}{\bar m}\right).
```

To see what that does, let’s refit at $`\tau = 1`$ with the same number
of types and compare how sharp the memberships are:

``` r

mos_t1 <- get_mosaic_types(sig, n_mosaic_types = 2:10, seed = 1, verbose = FALSE,
                           dmm_control = list(temperature = 1))
#> 48% of signature pairs share almost no class pair. The DMM does not fit on this distance, but each window carries little information, so expect diffuse memberships. smooth_signatures(), region-level input or a larger k_order sharpens them.
sharpness <- function(x) {
  top <- apply(x$memberships, 1, max)
  c(tau = x$dmm_control$temperature, 
    median_top = median(top),
    share_top_above_0.99 = mean(top > 0.99))
}
round(rbind(untempered = sharpness(mos_t1), auto = sharpness(mos)), 3)
#>              tau median_top share_top_above_0.99
#> untempered 1.000      1.000                0.845
#> auto       0.127      0.993                0.540
plot_mosaic_types(mos, geom = net$polygons)
```

![](reading-memberships_files/figure-html/tau1-1.png)

``` r

plot_mosaic_types(mos_t1, geom = net$polygons)
```

![](reading-memberships_files/figure-html/tau1-2.png)

Same mixture, same $`\alpha`$ and $`\pi`$, just less overconfident
memberships.

### `temperature = "calibrate"`

`"auto"` sets $`\tau`$ from the geometry of the windows alone.
`"calibrate"` tries to do better, by asking at which $`\tau`$ is the
posterior right about as often as it claims? First the number of types
is chosen at the `"auto"` value. Then `calibration_B` maps are simulated
from the fitted mixture, so the true type of every unit is known. The
model is refitted on each map, and for a grid of 25 values of $`\tau`$
between 0.01 and 1, the confidence of each unit’s top type is compared
with whether that type is correct.

The comparison uses the expected calibration error (ECE). Sort the units
into 10 bins by their top-type confidence $`\hat u_i = \max_k u_{ik}`$.
In each bin $`b`$, compare the mean confidence with the share that is
actually correct:

``` math
\mathrm{ECE}(\tau) = \sum_{b=1}^{10} \frac{n_b}{n}\,\Big|\,\underbrace{\frac{1}{n_b}\sum_{i \in b}\mathbf{1}[\hat k_i = k_i]}_{\text{accuracy}} - \underbrace{\frac{1}{n_b}\sum_{i \in b}\hat u_i}_{\text{confidence}}\,\Big|.
```

An ECE of 0 means “80% confident” really is right 80% of the time. The
$`\tau`$ with the smallest ECE wins.

``` r

mos_cal <- get_mosaic_types(sig, n_mosaic_types = mos$n_mosaic_types, seed = 1, verbose = FALSE,
                            dmm_control = list(temperature = "calibrate",
                                               calibration_B = 50))
#> 48% of signature pairs share almost no class pair. The DMM does not fit on this distance, but each window carries little information, so expect diffuse memberships. smooth_signatures(), region-level input or a larger k_order sharpens them.
unlist(mos_cal$calibration[c("tau_select", "tau")])
#> tau_select        tau 
#>  0.1269996  0.8254042
tb <- mos_cal$calibration$table              # tau, ece, mean_conf, accuracy
plot(tb$tau, tb$ece, type = "l", log = "x", xlab = "temperature", ylab = "ECE")
abline(v = mos_cal$calibration$tau, lty = 2)
```

![](reading-memberships_files/figure-html/calibrate-1.png)

This is not the default because the simulated maps come from the fitted
model itself. Thus it assumes that the model structure is right and it
assumes that neighboring signatures are unrelated, which is not true.
Similar to the selection of the optimal number of regions, there can be
multiple plausible values here and and typically pays off to explore
them.

A calibrated Level 3 membership is a model-based posterior, not an error
rate for your map. With `method = "pam"`, memberships are fuzzy degrees
computed from distances, they depend on `fuzziness`, and no calibration
applies.

## Reading the plots

Two plots summarize the memberships of all levels at once, without a
map.

``` r

plot_certainty(regions = reg, local = loc, meta = met, mosaic = mos)
```

![](reading-memberships_files/figure-html/certainty-1.png)

``` r

plot_margin(regions = reg, local = loc, meta = met, mosaic = mos)
```

![](reading-memberships_files/figure-html/certainty-2.png)

They look alike, but they answer different questions.

**[`plot_certainty()`](https://jonjup.github.io/pulseR/reference/plot_certainty.md)
shows how strongly units sit in their assigned type.** Certainty only
drop below $`1/k`$ after boundary reassignment, and $`k`$ differs
between levels. So raw certainty is not comparable across levels with
different $`k`$ values. The dotted line marks $`1/k`$. `rescale = TRUE`
stretches $`[1/k, 1]`$ onto $`[0, 1]`$:

``` math
\tilde c_i = \frac{c_i - 1/k}{1 - 1/k}.
```

Now 0 means “completely undecided” at every level.

**[`plot_margin()`](https://jonjup.github.io/pulseR/reference/plot_margin.md)
shows how often units sit between two types.** The margin has a floor of
0 at every $`k`$, so this is the plot for comparing levels and fits. The
dashed line and the percentage use `threshold` (default 0.1), so the
percentage is exactly $`\text{share}_\theta`$ from the margin section.
It is the same quantity as
`plot_regions(what = "transition", margin = )`.

**Both drop trivial units by default** (`drop_trivial = TRUE`). These
are units whose type had no competitor, such as units in a region with
only one local type. They are certain by construction and would only
inflate the picture. The number dropped is in the caption.

Keep in mind that the numbers mean different things at each level:
ensemble composition at Level 1, mixture posteriors at Level 2, tempered
posteriors at Level 3. So compare a level across fits freely. Compare
levels with each other more carefully.

For maps at the other levels:

``` r

plot_local_types(loc, "confidence", geom = net$polygons, regions = reg,
                 confidence = "joint")
```

![](reading-memberships_files/figure-html/level-maps-1.png)

``` r

plot_mosaic_types(mos, "confidence", geom = net$polygons)
```

![](reading-memberships_files/figure-html/level-maps-2.png)

In the local-type map, look for two kinds of faded cells. Bands of them
follow the regional boundaries; that is the $`w`$ part. Single faded
cells scattered inside the regions are cells whose `prec` falls between
the two types; that is the $`z`$ part.

[`plot_all_levels()`](https://jonjup.github.io/pulseR/reference/plot_all_levels.md)
draws every level side by side, and
[`plot_margin()`](https://jonjup.github.io/pulseR/reference/plot_margin.md)
next to it shows how much of each map is transitional.

## Rules of thumb

Do:

1.  **Rank units by margin** to find where a typology is ambiguous.
2.  **Map transition zones** with `plot_regions(what = "transition")`.
3.  **Compare a level across fits**, not one level’s raw certainty with
    another’s.
4.  **Report the margin share** (the percentage
    [`plot_margin()`](https://jonjup.github.io/pulseR/reference/plot_margin.md)
    prints) together with its threshold.
5.  **Report the ensemble settings** next to any membership figure.

Don’t:

1.  **Call a membership a probability of correct assignment**, at any
    level.
2.  **Apply a cut-off such as 0.95** as if it were a confidence level.
3.  **Row-normalize cohesion** or compare it between regions.
4.  **Compare raw certainty across levels** with different numbers of
    types.
5.  **Treat a calibrated Level 3 posterior as an error rate** for the
    map.

In the end, memberships tell you where the typology is stable under the
method and its settings. They don’t tell you whether the typology is
*right*. For that, you need tools that look outside the fit: split-half
stability and the spatial null (see the article on choosing the number
of regions), and
[`crosswalk_types()`](https://jonjup.github.io/pulseR/reference/crosswalk_types.md)
against an independent typology (`vignette("existing-typology")`).
