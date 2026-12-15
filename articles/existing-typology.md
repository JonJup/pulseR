# Working with an existing typology

A user might already have a typology like an ecoregion map or a
river-type system. pulseR offers three tools for questions that commonly
arise in these circumstances.

| Question | Tool |
|----|----|
| How well does my typology agree with the pulseR one, and where do they differ? | [`crosswalk_types()`](https://jonjup.github.io/pulseR/reference/crosswalk_types.md), [`plot_crosswalk()`](https://jonjup.github.io/pulseR/reference/plot_crosswalk.md) |
| Can pulseR refine my typology instead of replacing it? | `get_regions(prior_typology =, prior_strength = <number>)` |
| Can I keep my regions as they are and build local types and mosaic types on top? | `get_regions(prior_typology =, prior_strength = Inf)` |

We will use a small simulated example here. For a practical example
using *real* data please see the supplementary materials of \[add link
to paper\]. The example uses the bundled `pulse_grid` data set. So lets
start by having a look at it.

``` r

library(pulseR)
```

## The data set

`pulse_grid` has 300 squares arranged in a 15 $`\times`$ 20 gird. The
cells have a true region and a true local type and two variables which
were simulated accordingly.

``` r

head(pulse_grid)
#> Simple feature collection with 6 features and 5 fields
#> Geometry type: POLYGON
#> Dimension:     XY
#> Bounding box:  xmin: 0 ymin: 0 xmax: 6000 ymax: 1000
#> Projected CRS: ETRS89-extended / LAEA Europe
#>   ID     temp     prec true_region true_local                       geometry
#> 1  1 5.096767 599.8152           1          1 POLYGON ((0 0, 1000 0, 1000...
#> 2  2 3.548241 630.4097           1          1 POLYGON ((1000 0, 2000 0, 2...
#> 3  3 4.290503 601.5596           1          1 POLYGON ((2000 0, 3000 0, 3...
#> 4  4 4.506290 629.4029           1          1 POLYGON ((3000 0, 4000 0, 4...
#> 5  5 4.323415 594.1411           1          1 POLYGON ((4000 0, 5000 0, 5...
#> 6  6 3.915100 597.6845           1          1 POLYGON ((5000 0, 6000 0, 6...
```

The true regions look like this:

Lets go ahead and get the regions that pulseR estimates.

``` r

net <- build_network(pulse_grid, verbose = FALSE)
g   <- add_edge_weight(net, variables = c("temp"), verbose = FALSE)
reg <- get_regions(g, final_regions = 3, N_tree = 300, seed = 1, verbose = FALSE)
loc <- get_local_types(pulse_grid, regions = reg, units = g,
                       variables = c("prec"), n_local_types = 1:4)
met <- get_meta_types(loc, n_meta_types = 2:min(4, nrow(loc$key) - 1), seed = 1)
sig <- compute_all_signatures(as_mosaic_input(met), g, k_order = 2, verbose = FALSE)
mos <- get_mosaic_types(sig, n_mosaic_types = 2:5, seed = 1, verbose = FALSE)
#> 34% of signature pairs share almost no class pair. The DMM does not fit on this distance, but each window carries little information, so expect diffuse memberships. smooth_signatures(), region-level input or a larger k_order sharpens them.
```

``` r

pulse_grid$pulseR <- factor(reg$hard_labels)
mapview(pulse_grid, zcol = "pulseR")
```

Perfect recovery on this easy example.

The “existing typology” is constructed from the true regions, so the
answers are known. In your own data, replace `agency` with your polygons
and keep the `ID` column that links them to the units.

The stand-in “agency” typology is coarser than the true regions in one
place and finer in another, with 5% of the units mislabeled.

``` r

xy <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(pulse_grid)))
r  <- as.integer(factor(pulse_grid$true_region))

agency <- pulse_grid[, "ID"]                       # sf: ID + geometry
agency$type <- ifelse(r == 1,
                      ifelse(xy[, 1] < median(xy[r == 1, 1]), "west", "east"),
                      "upland")
set.seed(42)
flip <- sample(nrow(agency), round(0.05 * nrow(agency)))
agency$type[flip] <- sample(unique(agency$type), length(flip), replace = TRUE)
table(agency$type)
#> 
#>   east upland   west 
#>     64    189     47
```

Let’s have the two regionalization side by site.

``` r

mapview(agency, zcol = "type")|mapview(pulse_grid, zcol = "pulseR")
#> Loading required namespace: leaflet.extras2
```

Now we can turn to the first question form our table: How strongly do
they agree?

## Compare: `crosswalk_types()`

Looking at the two maps side by side, we can already see that they are
not the same. But “not the same” can mean very different things. Maybe
pulseR just splits some of the agency types into smaller pieces. That
would be fine: a finer typology that respects the old boundaries. Maybe
pulseR lumps some agency types together. Or maybe the two draw their
boundaries in different places altogether. These cases call for very
different reactions, and a single agreement number cannot tell them
apart.

There is a second question hiding here: *where* do they disagree?
Disagreement along a fuzzy boundary, where pulseR itself is unsure, is
expected. Disagreement in the middle of a region where pulseR is
confident is the interesting bit.

[`crosswalk_types()`](https://jonjup.github.io/pulseR/reference/crosswalk_types.md)
answers both. It lays the two typologies on top of each other, unit by
unit, and summarises three things: how much they agree overall, which
type maps onto which, and where on the map they disagree.

``` r

cw <- crosswalk_types(x = reg, external = agency, label = "type", units = g)
cw
#> <pulse_crosswalk> level: regions | 3 PULSE x 3 external types
#> Units: 300 matched (100.0% of typed PULSE units); 0 external unmatched; 0 without a PULSE type
#> Weights: unit counts | AMI: exact
#> 
#>              index crisp fuzzy
#>                ARI 0.407    NA
#>                AMI 0.512    NA
#>                NMI 0.516 0.495
#>                 VI 0.972 1.013
#>  H_ext_given_pulse 0.394 0.414
#>  H_pulse_given_ext 0.579 0.599
#>             purity 0.823 0.817
#>     inverse_purity 0.683 0.681
#>          cramers_v 0.657 0.648
#> 
#> Relations (crisp, nesting >= 0.70)
#>   PULSE types:    contains 1, nested 2
#>   external types: contains 1, nested 2
#>   'nested' PULSE types refine an external type; 'contains' PULSE types merge external types.
```

Before we read the output, three things about the call itself.

- **`units` links the rows.** We pass the graph (`g`), or a vector of
  IDs in graph vertex order. Rows are matched by ID, never by position.
  So if you sorted or filtered your table somewhere along the way,
  nothing gets silently mixed up.
- **`label` names one column** of the external typology. Pass several
  column names instead and the typology is read as fuzzy (more on that
  below).
- **`external` can be an `sf` object or a plain data frame.** The
  geometry is ignored.

### One table behind everything

Every number in the printout comes from a single cross-table. So it pays
to know what that table is.

We write the pulseR memberships as an $`N \times K`$ matrix $`U`$, with
$`N`$ units and $`K`$ pulseR types. The external typology becomes an
$`N \times L`$ matrix $`V`$ with $`L`$ external types. A crisp typology
is simply a matrix of zeros with a single 1 per row. Rows of both
matrices sum to 1. The unit weights $`w_i`$ go on the diagonal of a
matrix $`W`$ (all 1 unless you set `weights`, see below). The overlap
table is then

``` math
J = U^\top W V, \qquad J_{kl} = \sum_{i=1}^{N} w_i \, u_{ik} \, v_{il}.
```

$`J_{kl}`$ is how much of pulseR type $`k`$ falls into external type
$`l`$. This is the *fuzzy* overlap, `cw$overlap$fuzzy`. For the *crisp*
overlap, `cw$overlap$crisp`, we put the hard labels of both sides into
$`U`$ and $`V`$. $`J_{kl}`$ then just counts the units (or sums their
weights) that are type $`k`$ in pulseR and type $`l`$ in the external
map. `cw$overlap$counts` is the same table without weights, which we
call $`n_{kl}`$.

From here on we mostly use shares:

``` math
p_{kl} = \frac{J_{kl}}{\sum_{k,l} J_{kl}}, \qquad
p_{k\cdot} = \sum_l p_{kl}, \qquad
p_{\cdot l} = \sum_k p_{kl}.
```

$`p_{k\cdot}`$ is the share of the study area in pulseR type $`k`$, and
$`p_{\cdot l}`$ the share in external type $`l`$. Every index has a
crisp and a fuzzy version: the same formula, applied to the crisp or the
fuzzy $`J`$. The two exceptions are ARI and AMI, which only exist in a
crisp version (more on that below).

### How much do they agree?

The printout lists a whole bunch of indices. Start with **crisp AMI**,
the adjusted mutual information. Two random maps with a few types each
will agree somewhat just by chance. AMI subtracts that chance agreement,
so 0 means “no better than random” and 1 means “the same map”. It also
stays comparable when the two typologies have different numbers of
types.

Let’s see where that comes from. Most indices are built from entropies.
There is one for pulseR, one for the external map, and one for the two
together:

``` math
H(P) = -\sum_k p_{k\cdot} \log p_{k\cdot}, \qquad
H(E) = -\sum_l p_{\cdot l} \log p_{\cdot l}, \qquad
H(P,E) = -\sum_{k,l} p_{kl} \log p_{kl}.
```

The mutual information says how much knowing one map tells you about the
other:

``` math
I(P;E) = H(P) + H(E) - H(P,E).
```

It is 0 when the two maps are unrelated. NMI scales it by the mean of
the two entropies, so that two identical maps get 1:

``` math
\mathrm{NMI} = \frac{I(P;E)}{\tfrac{1}{2}\,[H(P) + H(E)]}.
```

Here is the catch. Even two completely unrelated maps share some
information in a finite sample, and the more types they have, the more.
AMI takes that expected chance share, $`\mathbb{E}[I]`$, out of both the
top and the bottom:

``` math
\mathrm{AMI} = \frac{I(P;E) - \mathbb{E}[I]}{\tfrac{1}{2}\,[H(P) + H(E)] - \mathbb{E}[I]}.
```

$`\mathbb{E}[I]`$ is the mutual information we would expect if we
shuffled the labels of one map at random, keeping the size of every type
fixed (Vinh et al. 2010). It is computed exactly from the unit counts
$`n_{kl}`$. For very large tables the exact sum gets expensive, and
pulseR switches to the approximation
$`\mathbb{E}[I] \approx (K-1)(L-1)/(2N)`$. `cw$settings$ami_method`
tells you which one you got.

ARI, the adjusted Rand index, gets to the same place by a different road
(Hubert & Arabie 1985). It looks at *pairs* of units and asks whether
the two maps agree on putting them together or apart. With row totals
$`a_k = \sum_l n_{kl}`$ and column totals $`b_l = \sum_k n_{kl}`$:

``` math
\mathrm{ARI} = \frac{\sum_{k,l} \binom{n_{kl}}{2} - Q}
                    {\tfrac{1}{2}\left[\sum_k \binom{a_k}{2} + \sum_l \binom{b_l}{2}\right] - Q},
\qquad
Q = \frac{\sum_k \binom{a_k}{2} \sum_l \binom{b_l}{2}}{\binom{N}{2}}.
```

$`Q`$ is the number of agreeing pairs expected by chance. Like AMI, ARI
is 0 for random agreement and 1 for identical maps. ARI is dominated by
the large types, AMI is fairer to the small ones. That is why we lead
with AMI.

The printout also has three simpler indices. Purity labels every pulseR
type with its most common external type and asks what share of the map
is then labelled right. Inverse purity does the same the other way
round:

``` math
\text{purity} = \sum_k \max_l p_{kl}, \qquad
\text{inverse purity} = \sum_l \max_k p_{kl}.
```

Careful with purity on its own. It hits 1 as soon as pulseR is finer
than the external map, even if pulseR chops every type into tiny bits.
Always read it together with inverse purity.

Finally, Cramér’s V treats the overlap like a contingency table:

``` math
V = \sqrt{\frac{1}{\min(K, L) - 1} \sum_{k,l} \frac{(p_{kl} - p_{k\cdot}\,p_{\cdot l})^2}{p_{k\cdot}\,p_{\cdot l}}}.
```

It is 0 under independence and 1 for a perfect association, but it has
no correction for chance.

### Which type goes where?

One number is a start, but users usually want to know what happened to
*their* types. That is what the `relation` column is for:

``` r

tp <- cw$types$pulse
tp[tp$basis == "crisp", ]
#>   type basis mass share best_match    p_best n_partners relation
#> 4   R1 crisp  105  0.35       east 0.5714286   2.140054 contains
#> 5   R2 crisp   90  0.30     upland 0.9444444   1.286530   nested
#> 6   R3 crisp  105  0.35     upland 0.9714286   1.159428   nested
```

Each pulseR type gets one of four labels.

- **`nested`**: the pulseR type sits inside one agency type. pulseR
  refines.
- **`contains`**: the pulseR type swallows several agency types. pulseR
  is coarser.
- **`1:1`**: a clean match.
- **`mixed`**: no clear correspondence.

The labels come from the row and column shares of $`J`$. For pulseR type
$`k`$, the share that falls into external type $`l`$ is

``` math
p(l \mid k) = \frac{J_{kl}}{\sum_{l'} J_{kl'}},
```

and its best match is the external type that takes the largest share,
$`l^*(k) = \arg\max_l p(l \mid k)`$. The same works the other way round,
giving $`p(k \mid l)`$ and $`k^*(l)`$. These are the `p_best` and
`best_match` columns. With the threshold $`\nu`$ set by `nesting`
(default 0.7), pulseR type $`k`$ is

- **`1:1`** if it is nested in $`l^*(k)`$ and $`l^*(k)`$ is in turn
  nested in $`k`$,
- otherwise **`nested`** if $`p(l^*(k) \mid k) \ge \nu`$,
- otherwise **`contains`** if at least one external type $`l`$ is nested
  in it, that is $`k^*(l) = k`$ and $`p(k \mid l) \ge \nu`$,
- otherwise **`mixed`**.

The `n_partners` column says over how many external types a pulseR type
is spread. It is the effective number of partners, the exponential of
the row entropy:

``` math
n_k = \exp\!\left(-\sum_l p(l \mid k) \log p(l \mid k)\right).
```

A value of 1 means a single partner. A value of 3 means the type is
spread evenly over three external types.

The two conditional entropies in the printout say the same thing in
numbers.

``` math
H(E \mid P) = H(P,E) - H(P), \qquad H(P \mid E) = H(P,E) - H(E).
```

$`H(E \mid P)`$ is how unsure you still are about the agency type once
you know the pulseR type. It is 0 when every pulseR type lies within one
agency type. $`H(P \mid E)`$ is the reverse, and is 0 when every agency
type lies within one pulseR type. Their sum is the variation of
information (Meilă 2007), a proper distance between two partitions:

``` math
\mathrm{VI} = H(E \mid P) + H(P \mid E).
```

VI is 0 only for identical maps. Splitting it into its two parts is what
tells refinement and coarsening apart.

In our example we built the agency map by merging two true regions into
“upland” and splitting the third into “west” and “east”. So we would
expect two pulseR regions nested in “upland”, and one that contains both
“west” and “east”.

### What if my typology is fuzzy?

Some typologies come with graded memberships: transition classes, or
class probabilities from a model. These go in as one column per type. To
try it, we turn our crisp agency map into a soft one, with 0.8 for the
assigned type and 0.1 for each of the others.

``` r

tys <- sort(unique(agency$type))
fz  <- sapply(tys, function(t) 0.7 * (agency$type == t) + 0.1)   # 0.8 / 0.1 / 0.1
colnames(fz) <- paste0("p_", tys)
agency_fz <- cbind(sf::st_drop_geometry(agency), fz)

cw_fz <- crosswalk_types(reg, agency_fz, label = colnames(fz), units = g)
cw_fz$agreement[cw_fz$agreement$index %in% c("ARI", "AMI", "NMI"), ]
#>   index     crisp     fuzzy
#> 1   ARI 0.4070108        NA
#> 2   AMI 0.5122919        NA
#> 3   NMI 0.5155755 0.2003274
```

If your rows don’t sum to 1, they are rescaled and you get a warning.
These columns simply become the matrix $`V`$ in $`J = U^\top W V`$.

Two caveats. ARI and AMI only exist for the crisp basis. Their chance
correction is built on integer counts $`n_{kl}`$, and there is no
standard way to do the same for a soft table. And the `fuzzy` column is
a membership-weighted overlap, not an expected agreement. pulseR
memberships are not calibrated probabilities (see
`vignette("reading-memberships")`). So read the fuzzy indices as “how
much do the boundary units move the crisp result”, not as a better
version of it.

### Not all units are the same size

So far every unit counted once. That is fine for a regular grid, but
real units can deviate considerably. If one large catchment counts as
much as a tiny one, the small ones dominate the result. `weights` takes
a column of `external`, for example area. Here we pretend the eastern
cells are four times larger.

``` r

agency$area <- ifelse(xy[, 1] > median(xy[, 1]), 4, 1)
cw_area <- crosswalk_types(reg, agency, "type", units = g, weights = "area")

idx <- c("ARI", "AMI", "NMI")
pick <- function(x) setNames(x$agreement$crisp[match(idx, x$agreement$index)], idx)
rbind(unweighted = pick(cw), weighted = pick(cw_area))
#>                  ARI       AMI       NMI
#> unweighted 0.4070108 0.5122919 0.5155755
#> weighted   0.4070108 0.5122919 0.4143876
c(overlap_mass = sum(cw_area$overlap$crisp), total_weight = sum(agency$area))
#> overlap_mass total_weight 
#>          750          750
```

Notice that ARI and AMI did not move. They are computed from the
unweighted counts $`n_{kl}`$, so they always count units. The weights
enter $`J`$ through $`W`$, and with it every index built from
$`p_{kl}`$: NMI, VI, the conditional entropies, purity and Cramér’s V.
The overlap tables now add up to the total area, so the figures below
read as shares of area.

## Seeing it: `plot_crosswalk()`

[`plot_crosswalk()`](https://jonjup.github.io/pulseR/reference/plot_crosswalk.md)
has five views, and each one answers one question.

**What kind of relationship is this?**

``` r

plot_crosswalk(cw, what = "plane")
```

![](existing-typology_files/figure-html/plane-1.png)

The whole crosswalk becomes one point in a square. Its coordinates are
the two conditional entropies from above, each scaled by the entropy of
its own map:

``` math
x = \frac{H(E \mid P)}{H(E)}, \qquad y = \frac{H(P \mid E)}{H(P)}.
```

$`x`$ is the share of the agency map’s information that pulseR does not
capture. $`y`$ is the share of pulseR’s information that the agency map
does not capture. Bottom-left means the two typologies are the same.
Top-left means pulseR refines the agency map. Bottom-right means pulseR
is coarser. Top-right means they have nothing to do with each other. The
fill is crisp AMI. This is the figure to put on a slide, and it can hold
several crosswalks at once (we use that further down).

**Which type goes where?**

``` r

plot_crosswalk(cw, what = "matrix")
```

![](existing-typology_files/figure-html/matrix-1.png)

Rows are pulseR types and columns are agency types. They are ordered so
that 1:1 matches line up on the diagonal and nested types form blocks.
The fill is the conditional share, $`p(l \mid k)`$ or $`p(k \mid l)`$,
and the size of each square is the joint mass $`J_{kl}`$. The labels
carry the relation from above: `=` for 1:1, `<` nested, `>` contains,
`~` mixed.

**What does each of my types become?**

``` r

plot_crosswalk(cw, what = "composition")
```

![](existing-typology_files/figure-html/composition-1.png)

One bar per agency type, split into its three largest pulseR partners,
that is the three largest $`p(k \mid l)`$. If you own a typology, this
is the lookup table you want. `side = "pulse"` flips it around.

**Where do they disagree, and does it matter?**

``` r

plot_crosswalk(cw, what = "map", geom = agency, panel = has_pw)
```

![](existing-typology_files/figure-html/map-1.png)

Only disagreement gets a colour, split by how certain pulseR is about
the unit. Disagreement at an uncertain boundary is expected.
Disagreement in a confident core is the finding. The panel on the right
needs patchwork.

Three numbers per unit go into this map, and you find all of them in
`cw$units`. The **certainty** of unit $`i`$ is its largest pulseR
membership, $`c_i = \max_k u_{ik}`$. Because a row of $`K`$ memberships
can never drop below $`1/K`$, the map rescales it first,

``` math
\tilde c_i = \frac{c_i - 1/K}{1 - 1/K},
```

so that 0 means “completely undecided” and 1 means “a single type”,
whatever $`K`$ is. A unit counts as confident when $`\tilde c_i`$ is at
least `certainty_cut` (default 0.5).

A unit is a **match** when its agency type $`e_i`$ is the best match of
its hard pulseR type $`h_i`$ in the crisp table, $`e_i = l^*(h_i)`$.

The **support** is the soft version of a match. It asks how strongly the
crosswalk predicts the unit’s agency type, averaged over the unit’s
pulseR memberships:

``` math
s_i = \sum_k u_{ik} \, p(e_i \mid k),
```

with $`p(l \mid k)`$ taken from the fuzzy table. For a fuzzy external
typology, the agency type is itself spread out, and the support becomes
$`s_i = \sum_l v_{il} \sum_k u_{ik} \, p(l \mid k)`$. `fill = "support"`
maps $`s_i`$ instead of the agree/disagree classes.

**Is disagreement concentrated where pulseR is unsure?**

``` r

plot_crosswalk(cw, what = "certainty")
```

![](existing-typology_files/figure-html/certainty-1.png)

This shows the match rate by pulseR certainty (in quintiles of $`c_i`$),
together with the overall and the chance rate. A curve that rises to the
right means the two maps agree where pulseR is sure and differ where it
is not.

If your audience does not speak information theory, `wording = "plain"`
swaps the axis and legend text for plainer words. And if you’d rather
make your own maps, `cw$units` has one row per unit (both labels,
`match`, `support`, `certainty`), ready to join to your polygons by ID.

## Going one level deeper

So far we compared regions. But often the external typology is not a
regional one at all. Think of habitat types or river types that occur
all over the study area. Those are closer to pulseR’s local types.

There is a catch, though. A local type only exists inside one region. So
if we compare local types against a habitat map, part of the agreement
comes from the regions, not from the local types. `local_scope` lets us
take that part out. Here the true local types play the habitat map.

``` r

habitat <- sf::st_drop_geometry(pulse_grid)[, c("ID", "true_local")]

cw_global <- crosswalk_types(loc, habitat, "true_local", units = g)
cw_within <- crosswalk_types(loc, habitat, "true_local", units = g,
                             local_scope = "within_region")
ami_of <- function(x) x$agreement$crisp[x$agreement$index == "AMI"]
c(global = ami_of(cw_global), within_region = ami_of(cw_within))
#>        global within_region 
#>     0.5876253     1.0000000
br <- cw_within$by_region
br[br$index == "AMI", ]
#>    region index crisp fuzzy n_units mass_crisp mass_fuzzy ami_method
#> 2       1   AMI     1    NA     105        105        105      exact
#> 13      2   AMI     1    NA      90         90         90      exact
#> 24      3   AMI     1    NA     105        105        105      exact
```

- **`"global"`** (the default) treats every region-by-type combination
  as its own class. Whatever the regions already explain counts as
  agreement.
- **`"within_region"`** computes every index inside each region $`r`$
  and then takes a weighted mean. That isolates what Level 2 adds.

The weighted mean is

``` math
\bar I = \frac{\sum_r m_r \, I_r}{\sum_r m_r},
```

where $`I_r`$ is the index within region $`r`$. For ARI and AMI, $`m_r`$
is the number of units in the region. For all other indices it is the
region’s mass in the crisp overlap, which is the same thing unless you
set `weights`. The per-region values are in `cw_within$by_region`.

If you want the local types pooled across regions instead, pass the
meta-types. And to compare all levels in one go, pass a named list:

``` r

cw_all <- crosswalk_types(list(regions = reg, meta = met, mosaic = mos),
                          habitat, "true_local", units = g)
cw_all
#> <pulse_crosswalk_set> 3 levels
#> 
#>    level n_types n_units   ARI   AMI NMI_crisp NMI_fuzzy H_ext_given_pulse
#>  regions       3     300 0.173 0.148     0.151     0.150             0.558
#>     meta       2     300 1.000 1.000     1.000     1.000             0.000
#>   mosaic       3     300 0.671 0.655     0.656     0.554             0.125
#>  H_pulse_given_ext
#>              0.961
#>              0.000
#>              0.471
#> 
#> Compare levels on AMI; NMI rises with the number of types.
```

Compare the levels on AMI, not NMI, since they have different numbers of
types.

## When the typology is a patchwork

Many typologies were never designed as one system. Each country, basin
or monitoring programme built its own, with its own labels, and someone
stitched them together later. That creates a trap. The patch borders
alone already tell you a lot about the label. So any map that changes
across the study area will seem to agree with the patchwork, whether or
not it agrees within each patch.

In terms of the formulas above: the patch is part of every label, so it
adds its own share to $`I(P;E)`$. A pulseR map that only gets the patch
border right already scores.

The way out is to compare each patch on its own. We build a toy
patchwork: a western and an eastern system, each splitting its own half
into warm and cold.

``` r

parts <- pulse_grid[, "ID"]
parts$jur  <- ifelse(xy[, 1] < median(xy[, 1]), "west", "east")
parts$type <- paste(parts$jur,
                    ifelse(pulse_grid$temp > ave(pulse_grid$temp, parts$jur, FUN = median),
                           "warm", "cold"), sep = "_")

cw_whole <- crosswalk_types(reg, parts, "type", units = g)
cw_west  <- crosswalk_types(reg, parts[parts$jur == "west", ], "type", units = g,
                            min_coverage = 0)
cw_east  <- crosswalk_types(reg, parts[parts$jur == "east", ], "type", units = g,
                            min_coverage = 0)

c(whole = ami_of(cw_whole), west = ami_of(cw_west), east = ami_of(cw_east))
#>     whole      west      east 
#> 0.6087787 0.4177768 0.4177768
```

`min_coverage = 0` switches off the warning that only part of the units
found a match. Here that is on purpose.

The whole-map value comes out higher because the west/east border is
baked into every label. The per-part values answer the question we
actually care about: does each system agree with pulseR *inside its own
patch*? The plane view shows all three at once.

``` r

plot_crosswalk(list(whole = cw_whole, west = cw_west, east = cw_east), what = "plane")
```

![](existing-typology_files/figure-html/parts-plane-1.png)

## Updating a typology: `prior_strength`

Comparing is often only the first step. Instead of comparing pulseR
*against* the prior map, we can build it *on top of* it.

Here is how that works. Level 1 cuts many spanning trees into pieces and
then looks for the consensus. With a prior, edges that join two units of
the *same* prior type become harder to cut. The ensemble then tends to
keep the prior regions together, and to cut where both the data and the
prior agree there should be a boundary. Where the data push hard enough,
they can still overrule the prior.

``` r

prior <- agency$type[match(igraph::V(g)$polygon_id, agency$ID)]   # graph vertex order

fit_prior <- function(s)
  get_regions(g, final_regions = 3, N_tree = 300, prior_typology = prior,
              prior_strength = s, seed = 1, verbose = FALSE, refine_boundary = FALSE)
lambda <- c(0,2,4)
fits   <- setNames(lapply(lambda, fit_prior), lambda)
```

Below you see the agency map, the pulseR types without prior, and the
pulseR types with prior.

`prior_typology` is one label per unit, in graph vertex order. That is
why we match by ID in the first line instead of just taking
`agency$type`. You can also give the name of a vertex attribute on the
graph. `NA` means “no prior here”.

`prior_strength` sets how hard the nudge is. It is measured in standard
deviations of the log edge weights. At 0 the prior is ignored. At 1 an
edge inside an agency type is as hard to cut as an edge one standard
deviation lighter. Because of that unit, a value means the same thing on
any data set. It is not a probability, though, and there is no “right”
value.

So let’s try a few and see what happens.

``` r

ami_vs <- function(f, ext, lab) ami_of(crosswalk_types(f, ext, lab, units = g))
data.frame(
  prior_strength   = lambda,
  AMI_vs_prior     = sapply(fits, ami_vs, agency, "type"),
  AMI_vs_true      = sapply(fits, ami_vs, sf::st_drop_geometry(pulse_grid), "true_region"),
  share_transition = sapply(fits, function(f) mean(f$fit$margin <= 0.1)),
  row.names = NULL)
#>   prior_strength AMI_vs_prior AMI_vs_true share_transition
#> 1              0    0.5122919   1.0000000      0.000000000
#> 2              2    0.5122919   1.0000000      0.000000000
#> 3              4    0.6227498   0.7215523      0.003333333
```

It is tempting to read this table as “the stronger the prior, the
better”. Don’t.

- **`AMI_vs_prior` has to go up.** The harder we pull towards the agency
  map, the more the result looks like it. That tells you how hard you
  pulled, not whether the agency map is right.
- **The honest evidence is the `prior_strength = 0` row.** That fit
  never saw the agency map. Report its crosswalk, and report the
  strength you used for any updated map.
- **`AMI_vs_true` only exists because this is a simulation.** With real
  data, compare against an independent typology, or use the checks from
  the article on choosing the number of regions.
- **`final_regions` is still your call.** The prior can have a different
  number of types than the fit. The regions are numbered anew, so
  crosswalk them against the prior to see which is which.

To see where the updated map moved away from the agency map, use the map
view again:

``` r

cw_up <- crosswalk_types(fits[["2"]], agency, "type", units = g)
plot_crosswalk(cw_up, what = "map", geom = agency, panel = FALSE)
```

![](existing-typology_files/figure-html/prior-map-1.png)

One trap: if you hand your own `trees` to
[`get_regions()`](https://jonjup.github.io/pulseR/reference/get_regions.md),
the prior is taken from those trees and `prior_typology` is ignored. In
that case sample the trees with
`sample_spanning_trees(prior_typology = )`.

## Keeping a typology as it is: `prior_strength = Inf`

Sometimes the regions are simply not up for debate. They were set by
law, or by a decision that nobody wants to reopen. You can still use
pulseR to find local types inside those regions and mosaic types around
them.

`prior_strength = Inf` does exactly that. It skips the trees and the
consensus altogether and returns the agency map as Level 1. Every unit
gets a membership of 1 for its own type. There is no contiguity repair
and no boundary refinement: the labels are used as they are.

``` r

reg_inf <- get_regions(g, final_regions = 3, N_tree = 50,   # both ignored with Inf
                       prior_typology = prior, prior_strength = Inf, verbose = FALSE)
reg_inf$k
#> [1] 3
cw_inf <- crosswalk_types(reg_inf, agency, "type", units = g)
cw_inf$agreement[cw_inf$agreement$index %in% c("ARI", "AMI"), ]   # both 1
#>   index crisp fuzzy
#> 1   ARI     1    NA
#> 2   AMI     1    NA
```

The crosswalk against the agency map is perfect, as it should be. The
regions are numbered in the alphabetical order of the agency labels.

The result looks like any other region object, so the rest of the
pipeline just carries on:

``` r

loc_inf <- get_local_types(pulse_grid, regions = reg_inf, units = g,
                           variables = c("temp", "prec"), n_local_types = 1:3)
loc_inf
#> <pulse_local_types>  300 units x 9 local types across 3 regions
#>   types per region: 3, 3, 3
#>   weights = memberships | cutoff = 0.1 | 2 predictor(s)
#>   covariance model per region: VII x2, VVI x1
#>   mean certainty = 0.996 | mean normalised entropy = 0.006
```

What if the agency map does not cover the whole study area? Units
without a label get an `NA` region and a row of zeros as memberships.
Level 2 then returns them as `NA`, with a warning.

``` r

prior_part <- prior
prior_part[1:20] <- NA
reg_part <- get_regions(g, final_regions = 3, N_tree = 50, prior_typology = prior_part,
                        prior_strength = Inf, verbose = FALSE)
table(covered = reg_part$coverage)
#> covered
#> FALSE  TRUE 
#>    20   280
```

One thing you lose: `reg_inf$fit` is `NULL`. With no ensemble there is
no margin and no cohesion, so plots that need them only work on a fitted
object.

## So which one do I need?

| You want to | Use | Report |
|----|----|----|
| Show how your typology relates to pulseR | [`crosswalk_types()`](https://jonjup.github.io/pulseR/reference/crosswalk_types.md) at `prior_strength = 0` | Crisp AMI, relations, the `"plane"` or `"matrix"` figure |
| Find where your typology looks wrong | The `"map"` and `"certainty"` figures | Which disagreements are in confident cores |
| Update your typology with new data | `prior_strength` in a range, e.g. 0 to 4 | The sweep, the strength used, and the strength-0 crosswalk |
| Keep your regions and build on them | `prior_strength = Inf` | That Level 1 is given, not estimated |
| Compare a typology built from parts | One crosswalk per part, `min_coverage = 0` | The `"plane"` figure with all parts |

## References

Hubert, L. & Arabie, P. (1985). Comparing partitions. *Journal of
Classification*, 2, 193–218.

Meilă, M. (2007). Comparing clusterings: an information based distance.
*Journal of Multivariate Analysis*, 98, 873–895.

Vinh, N. X., Epps, J. & Bailey, J. (2010). Information theoretic
measures for clusterings comparison: variants, properties, normalization
and correction for chance. *Journal of Machine Learning Research*, 11,
2837–2854.
