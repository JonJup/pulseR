# Getting started with pulseR

pulseR builds a three-level spatial typology from a map of units
(polygons or grid cells) and a table of predictors:

| Level | Output | Method | Function |
|----|----|----|----|
| 1 | Contiguous regions | Ensemble of spanning-tree partitions, consensus by salso | [`get_regions()`](https://jonjup.github.io/pulseR/reference/get_regions.md) |
| 2 | Local types within each region | Membership-weighted Gaussian mixtures | [`get_local_types()`](https://jonjup.github.io/pulseR/reference/get_local_types.md) |
| 2b | Meta-types shared across regions | Merge local types by density overlap | [`get_meta_types()`](https://jonjup.github.io/pulseR/reference/get_meta_types.md) |
| 3 | Mosaic types | Mixture model on neighbourhood co-occurrence signatures | [`get_mosaic_types()`](https://jonjup.github.io/pulseR/reference/get_mosaic_types.md) |

Every level returns graded memberships as well as hard labels. This
vignette runs the whole pipeline on the bundled `pulse_grid` data set.

``` r

library(pulseR)
```

## The example data

`pulse_grid` is a 20 x 15 grid of 1 km cells with planted structure:
three regions (signal in `temp`), two local types shared across regions
(signal in `prec`), and local-type proportions that differ between
regions. The columns `true_region` and `true_local` hold the planted
labels. Columns named `true_*` are never used as predictors unless you
name them.

``` r

pulse_grid
#> Simple feature collection with 300 features and 5 fields
#> Geometry type: POLYGON
#> Dimension:     XY
#> Bounding box:  xmin: 0 ymin: 0 xmax: 20000 ymax: 15000
#> Projected CRS: ETRS89-extended / LAEA Europe
#> First 10 features:
#>    ID      temp     prec true_region true_local                       geometry
#> 1   1  5.096767 599.8152           1          1 POLYGON ((0 0, 1000 0, 1000...
#> 2   2  3.548241 630.4097           1          1 POLYGON ((1000 0, 2000 0, 2...
#> 3   3  4.290503 601.5596           1          1 POLYGON ((2000 0, 3000 0, 3...
#> 4   4  4.506290 629.4029           1          1 POLYGON ((3000 0, 4000 0, 4...
#> 5   5  4.323415 594.1411           1          1 POLYGON ((4000 0, 5000 0, 5...
#> 6   6  3.915100 597.6845           1          1 POLYGON ((5000 0, 6000 0, 6...
#> 7   7  5.209218 619.2948           1          1 POLYGON ((6000 0, 7000 0, 7...
#> 8   8  8.924273 639.7177           2          1 POLYGON ((7000 0, 8000 0, 8...
#> 9   9 10.614739 550.1442           2          1 POLYGON ((8000 0, 9000 0, 9...
#> 10 10  8.949829 598.6605           2          1 POLYGON ((9000 0, 10000 0, ...
```

## Step 1: build the network

Units that share a boundary become neighbours. The `ID` column is stored
on the graph as `polygon_id`; every later step matches rows by this ID,
never by row position.

``` r

net <- build_network(pulse_grid, verbose = FALSE)
g   <- add_edge_weight(net, variables = c("temp", "prec"), verbose = FALSE)
g
#> IGRAPH d80b9a8 UNW- 300 565 -- 
#> + attr: bridge_scale_default (g/n), env (g/n), bridge_scale (g/n),
#> | polygon_id (v/n), name (v/c), bridge (e/l), bridge_dist (e/n), eid
#> | (e/n), weight (e/n), weight_env (e/n)
#> + edges from d80b9a8 (vertex names):
#>  [1] 1 --2  1 --21 2 --3  2 --22 3 --4  3 --23 4 --5  4 --24 5 --6  5 --25
#> [11] 6 --7  6 --26 7 --8  7 --27 8 --9  8 --28 9 --10 9 --29 10--11 10--30
#> [21] 11--12 11--31 12--13 12--32 13--14 13--33 14--15 14--34 15--16 15--35
#> [31] 16--17 16--36 17--18 17--37 18--19 18--38 19--20 19--39 20--40 21--22
#> [41] 21--41 22--23 22--42 23--24 23--43 24--25 24--44 25--26 25--45 26--27
#> [51] 26--46 27--28 27--47 28--29 28--48 29--30 29--49 30--31 30--50 31--32
#> + ... omitted several edges
```

[`add_edge_weight()`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md)
standardises the predictors, sets each edge weight to the Euclidean
distance between its two units, and stores the predictor matrix on the
graph. Level 1 cuts trees on that stored matrix.

Islands and topology gaps are joined by *bridge* edges
(`connect_islands = TRUE`). Bridges are flagged, penalised by their
length, and excluded from Level 3 neighbourhoods.

## Step 2: regions (Level 1)

You choose the number of regions. `N_tree` is the ensemble size; 50 is
enough for a demonstration, use a few hundred for real analyses.

``` r

reg <- get_regions(g, final_regions = 3, N_tree = 50, seed = 1, verbose = FALSE)
reg
#> <pulse_regions>  300 units x 3 regions | single configuration
#>   regions_per_partition = 9 | weight_exponent = 4 | N_tree = 50
#>   cut_rule = ssd | refine_boundary = TRUE | min_size = 5
#>   mean normalised entropy = 0.043 | prior_strength = 0
```

What happens inside:

1.  `N_tree` spanning trees are sampled from the graph with perturbed
    edge weights.
2.  Each tree is cut into `regions_per_partition` contiguous pieces
    (default: three times `final_regions`). Each cut maximises the drop
    in within-piece sum of squares, drawn at random with strength
    `weight_exponent`.
3.  salso finds the consensus partition with `final_regions` regions.
    Regions that fall apart are repaired, and boundary units are moved
    where that lowers the within-region sum of squares without breaking
    contiguity.

`reg$memberships` holds the composition matrix: for each unit, the share
of its ensemble piece-mates that belong to each consensus region. Rows
sum to 1.

``` r

head(round(reg$memberships, 2))
#>      [,1] [,2] [,3]
#> [1,] 0.99 0.01    0
#> [2,] 0.99 0.01    0
#> [3,] 0.99 0.01    0
#> [4,] 0.99 0.01    0
#> [5,] 0.99 0.01    0
#> [6,] 0.97 0.03    0
summary(reg$fit$margin)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.1750  0.9874  0.9885  0.9764  1.0000  1.0000
```

The *margin* (highest minus second-highest membership) is near 0 at
region boundaries and near 1 in region cores.

**Memberships are not probabilities.** They show how consistently the
ensemble places a unit, not the probability that its label is wrong. Use
them to rank units by ambiguity and to map transition zones.

``` r

plot_regions(reg, "map", geom = net$polygons)
```

![](pulseR_files/figure-html/map-regions-1.png)

``` r

plot_regions(reg, "transition", geom = net$polygons, margin = 0.1)
```

![](pulseR_files/figure-html/map-regions-2.png)

`net$polygons` is the cleaned geometry that
[`build_network()`](https://jonjup.github.io/pulseR/reference/build_network.md)
used, so its rows are in graph vertex order.

## Step 3: local types (Level 2)

One weighted Gaussian mixture is fitted per region. Each unit enters a
region’s fit weighted by its membership in that region, so boundary
units inform both neighbouring regions. The number of types and the
covariance model are chosen per region by weighted BIC.

``` r

loc <- get_local_types(pulse_grid, regions = reg, units = g,
                       variables = c("temp", "prec"), n_local_types = 1:4)
loc
#> <pulse_local_types>  300 units x 7 local types across 3 regions
#>   types per region: 1, 3, 3
#>   weights = memberships | cutoff = 0.1 | 2 predictor(s)
#>   covariance model per region: VII x2, EEE x1
#>   mean certainty = 0.984 | mean normalised entropy = 0.030
```

`units = g` tells the function to match `pulse_grid` rows to the regions
by ID. Without it, rows are matched by position, which silently gives
wrong types if the table was sorted or filtered after the network was
built.

A unit’s local-type membership is its region membership times its
within-region type probability. Local types therefore never change the
regions.

## Step 4: meta-types (Level 2b)

A local type belongs to exactly one region, so a map of local types also
encodes the region map.
[`get_meta_types()`](https://jonjup.github.io/pulseR/reference/get_meta_types.md)
merges local types from different regions whose fitted densities
overlap, so that recurring types get one label everywhere.

``` r

n_lt <- nrow(loc$key)                      # number of local types
met  <- get_meta_types(loc, n_meta_types = 2:min(4, n_lt - 1), seed = 1)
#> Warning: The largest height gap is at n_meta_types = 4, the largest candidate.
#> A finer cut may have a larger gap; extend `n_meta_types`.
met
#> <pulse_meta_types>  7 local types -> 4 meta-types (bhattacharyya, average linkage)
#>   regions per meta-type: median 1, min 1 | 75% confined to one region
#>   ARI(meta-type, region) = -0.167  -- lower is better here
#>   n_meta_types chosen by gap: largest height gap (0.0234, 1.4 x median)
#>   mean certainty = 0.997
tabulate_meta_regions(met)
#>     region
#> meta 1 2 3
#>    1 1 2 1
#>    2 0 1 0
#>    3 0 0 1
#>    4 0 0 1
```

A useful meta-type occurs in several regions. The printed ARI between
meta-types and regions should be low.

## Step 5: mosaic types (Level 3)

Level 3 describes what surrounds each unit. For every unit, the
*signature* is the co-occurrence of meta-types over neighbouring pairs
within `k_order` steps on the graph. A Dirichlet-multinomial mixture
then groups units with similar signatures.

``` r

mi  <- as_mosaic_input(met)
sig <- compute_all_signatures(mi, g, k_order = 2, verbose = FALSE)
mos <- get_mosaic_types(sig, n_mosaic_types = 2:5, seed = 1, verbose = FALSE)
#> 44% of signature pairs share almost no class pair. The DMM does not fit on this distance, but each window carries little information, so expect diffuse memberships. smooth_signatures(), region-level input or a larger k_order sharpens them.
mos
#> <pulse_mosaic_types>  300 units x 2 mosaic types | dmm | distance = js
#>   saturation = 0.44 | mean certainty = 0.748
mos$validity[, c("k", "ICL", "R2_JS", "n_empty")]
#>   k      ICL     R2_JS n_empty
#> 1 2 785.3948 0.1116893       0
#> 2 3 903.7424 0.1550915       0
#> 3 4 945.7041 0.4263409       0
#> 4 5 943.7392 0.5539990       0
```

The number of mosaic types is chosen by ICL. Mosaic memberships are
posterior type probabilities, tempered for the overlap of neighbourhoods
(each edge appears in many neighbourhoods). Read them as “which type,
and how confidently”.

Two choices matter most:

- **`k_order`** sets the window size. Too small and signatures are
  noisy; too large and every window looks like the study-area average.
  [`check_k_order()`](https://jonjup.github.io/pulseR/reference/check_k_order.md)
  compares several orders.
- **The input level.** Build signatures on meta-types, as here.
  Signatures on local types encode region identity, and the mosaic level
  then tends to reproduce the region map.

The printed *saturation* is the share of signature pairs at the distance
ceiling. Above about 0.3, the signatures barely overlap and any
partition is close to arbitrary.

## All levels together

``` r

plot_all_levels(regions = reg, local = loc, meta = met, mosaic = mos,
                geom = net$polygons)
```

![](pulseR_files/figure-html/all-levels-1.png)

``` r

plot_margin(regions = reg, local = loc, meta = met, mosaic = mos)
```

![](pulseR_files/figure-html/all-levels-2.png)

Region and local-type panels share one palette, so the nesting is
visible. Meta-type and mosaic panels use their own palettes, because
they are not nested in the regions.

## Comparing with another typology

[`crosswalk_types()`](https://jonjup.github.io/pulseR/reference/crosswalk_types.md)
compares any level with an existing typology on the same units: an
agency classification, an ecoregion map, or another pulseR run. Here the
planted labels serve as the external typology.

``` r

truth <- sf::st_drop_geometry(pulse_grid)[, c("ID", "true_region", "true_local")]

cw_reg <- crosswalk_types(reg, truth, label = "true_region", units = g)
cw_reg
#> <pulse_crosswalk> level: regions | 3 PULSE x 3 external types
#> Units: 300 matched (100.0% of typed PULSE units); 0 external unmatched; 0 without a PULSE type
#> Weights: unit counts | AMI: exact
#> 
#>              index crisp fuzzy
#>                ARI 0.359    NA
#>                AMI 0.439    NA
#>                NMI 0.443 0.413
#>                 VI 1.184 1.247
#>  H_ext_given_pulse 0.626 0.658
#>  H_pulse_given_ext 0.558 0.589
#>             purity 0.700 0.694
#>     inverse_purity 0.720 0.717
#>          cramers_v 0.637 0.625
#> 
#> Relations (crisp, nesting >= 0.70)
#>   PULSE types:    1:1 1, contains 1, mixed 1
#>   external types: 1:1 1, mixed 1, nested 1
#>   'nested' PULSE types refine an external type; 'contains' PULSE types merge external types.
```

``` r

ami <- function(cw) cw$agreement$crisp[cw$agreement$index == "AMI"]
c(regions     = ami(cw_reg),
  meta_types  = ami(crosswalk_types(met, truth, "true_local",  units = g)),
  mosaic      = ami(crosswalk_types(mos, truth, "true_region", units = g)))
#>    regions meta_types     mosaic 
#>  0.4390898  0.4008619  0.5945905
```

Meta-types are compared with the planted local types. In `pulse_grid`
the local-type proportions differ between regions, so the mosaic types
are expected to follow the planted regions.

``` r

plot_crosswalk(cw_reg, what = "matrix")
```

![](pulseR_files/figure-html/crosswalk-plot-1.png)

Crisp AMI is the headline index. Fuzzy indices show how much boundary
units change it.

## Choosing the number of regions

`final_regions` is your decision. pulseR offers three aids. The chunks
below are not run when the vignette is built; each takes a few minutes
on this grid.

**Tuning.** Several values of `final_regions` (or of `N_tree`,
`weight_exponent`, `regions_per_partition`) trigger
[`tune_regions()`](https://jonjup.github.io/pulseR/reference/tune_regions.md).
Configurations are ranked by a Borda vote over `CH_FIT` (pseudo-F of the
regions on the predictors) and `STAB` (agreement between consensus fits
on two disjoint halves of the ensemble).

``` r

reg_t <- get_regions(g, final_regions = 2:5, N_tree = 50, stability_B = 5,
                     seed = 1, verbose = FALSE)
reg_t$tuning_log[, c("final_regions", "CH_FIT", "STAB", "score")]
```

**Suggestion against a spatial null** (experimental).
[`suggest_regions()`](https://jonjup.github.io/pulseR/reference/suggest_regions.md)
builds one nested path of partitions and compares how fast the
within-region sum of squares falls with the same path on randomised
data. The randomisation keeps each predictor’s spatial autocorrelation,
so smooth gradients alone do not count as regions.

``` r

s <- suggest_regions(g, k_range = 2:6, N_tree = 50, B = 19, seed = 1,
                     verbose = FALSE)
s
s$support[, c("k", "gap", "gap_se", "in_gap_set", "merge_p")]
```

Read the `support` table, not only `s$k`. In simulations the default
rule was exact or within one region at moderate to strong signal, and
tended to suggest too few regions when boundaries were weak or graded.

**Null baseline for a fitted k.**
[`compute_null_baseline()`](https://jonjup.github.io/pulseR/reference/compute_null_baseline.md)
asks whether a fit beats data that are as spatially smooth but have no
discrete regions. Use the same ensemble settings as the observed fit.

``` r

nb <- compute_null_baseline(g, final_regions = 3, N_tree = 50, B = 19,
                            observed = reg, seed = 1, verbose = FALSE)
nb$summary[nb$summary$criterion %in% c("CH_FIT", "STAB"),
           c("criterion", "observed", "null_mean", "excess", "p")]
```

`B = 19` is the minimum for a test at the 5% level.

## Edge weights from another model

Edge weights do not have to come from
[`add_edge_weight()`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md).
Any graph with a numeric `weight` edge attribute works. Store the
predictor matrix with
[`set_env()`](https://jonjup.github.io/pulseR/reference/set_env.md) so
the default cut rule and boundary refinement can use it. For weights
from a generalised dissimilarity model (GDM), store the
I-spline-transformed predictors with `scale = FALSE`.

``` r

g_own <- set_env(g_own, env = my_predictors, variables = my_vars, scale = FALSE)
reg   <- get_regions(g_own, final_regions = 6, N_tree = 300, seed = 1)
```

[`compute_null_baseline()`](https://jonjup.github.io/pulseR/reference/compute_null_baseline.md)
and
[`suggest_regions()`](https://jonjup.github.io/pulseR/reference/suggest_regions.md)
need weights that are Euclidean distances on the stored matrix, so they
do not apply to GDM weights. See
[`?set_env`](https://jonjup.github.io/pulseR/reference/set_env.md).

## Scaling up

- **Data larger than memory:** `build_network(chunked = TRUE)` and
  `add_edge_weight(chunked = TRUE)` read GeoParquet chunks.
- **Large N:** above `large_n_threshold` units (default 20 000), the
  consensus runs on a sample of `sample_size` units and the rest are
  assigned and refined.
  [`suggest_regions()`](https://jonjup.github.io/pulseR/reference/suggest_regions.md)
  switches to superpixels above `spectral_max` units.
- **Reproducibility:** every function with a `seed` argument restores
  your RNG state on exit.
- **Projected CRS:** distances, snapping and bridge lengths use the
  units of the CRS. Project geographic coordinates first.

## Summary

``` r

net <- build_network(units_sf)
g   <- add_edge_weight(net, variables = vars)
reg <- get_regions(g, final_regions = k, N_tree = 300, seed = 1)
loc <- get_local_types(units_sf, regions = reg, units = g, variables = vars)
met <- get_meta_types(loc)
sig <- compute_all_signatures(as_mosaic_input(met), g, k_order = 2)
mos <- get_mosaic_types(sig, seed = 1)
crosswalk_types(reg, external_typology, label = "type", units = g)
```
