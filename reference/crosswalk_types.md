# Crosswalk a pulseR typology against an external typology

Cross-tabulates a pulseR typology (any level) against an existing
typology defined on the same spatial units (an existing ecoregion map,
an agency classification, a land-system map, or another pulseR run) and
summarizes how the two correspond: overall agreement, which types map
onto which, and where on the map they disagree.

## Usage

``` r
crosswalk_types(
  x,
  external,
  label,
  units,
  id = NULL,
  weights = NULL,
  local_scope = c("global", "within_region"),
  nesting = 0.7,
  min_coverage = 0.95,
  ami_max_terms = 5e+07
)

# S3 method for class 'pulse_crosswalk'
print(x, ...)

# S3 method for class 'pulse_crosswalk_set'
print(x, ...)
```

## Arguments

- x:

  A `pulse_regions`, `pulse_regions_tuning`, `pulse_local_types`,
  `pulse_meta_types` or `pulse_mosaic_types` object, or a named list of
  such objects (for example
  `list(regions = reg, local = loc, mosaic = mos)`) to crosswalk every
  level in one call.

- external:

  An sf object or data frame with one row per unit. Geometry is ignored;
  units are matched by `id`.

- label:

  Name of the column holding the external type (crisp), or a character
  vector of column names holding external memberships (fuzzy). Fuzzy
  rows are renormalized to sum to one, with a warning if needed.

- units:

  Unit identifiers of `x` in graph vertex order: either a vector, or the
  igraph object returned by
  [`build_network()`](https://jonjup.github.io/pulseR/reference/build_network.md),
  whose `polygon_id` vertex attribute is used. Rows are never matched by
  position.

- id:

  Name of the identifier column in `external`. `NULL` (default) uses
  `"ID"` or `"id"`. Identifiers are compared as character strings.

- weights:

  `NULL` (default; every unit counts once) or the name of a non-negative
  numeric column in `external`, such as polygon area. Weights enter the
  overlap tables and information-based indices. ARI and AMI always use
  unit counts, because chance correction needs integer counts.

- local_scope:

  `"global"` (default) or `"within_region"`. Used for
  `pulse_local_types` only; see the Level 2 scope section.

- nesting:

  Share in \\(0.5, 1\]\\ above which a type counts as lying within one
  type of the other typology. Default 0.7.

- min_coverage:

  Warn when fewer than this share of typed PULSE units find a usable
  external match. Default 0.95. Set it to 0 when `external` deliberately
  covers only part of the study area, such as one basin, jurisdiction or
  survey region. Counts stay in `coverage`.

- ami_max_terms:

  Largest number of hypergeometric terms for the exact expected mutual
  information. Above it the asymptotic approximation \\(K-1)(L-1)/(2N)\\
  is used. The method used is reported in `settings`. Default `5e7`.

- ...:

  Unused.

## Value

For a single object, a list of class `"pulse_crosswalk"`:

- `level`, `scope`:

  Level crosswalked and the local scope.

- `overlap`:

  K x L matrices (PULSE types in rows): `fuzzy` and `crisp` weighted
  overlap, and unweighted crisp `counts`.

- `conditional`:

  Row and column conditionals of both overlaps: `ext_given_pulse` (what
  a PULSE type contains) and `pulse_given_ext` (where an external type
  goes).

- `agreement`:

  Data frame with columns `index`, `crisp` and `fuzzy`. Indices: ARI,
  AMI, NMI (arithmetic normalization), VI and its two parts
  `H_ext_given_pulse` (zero when PULSE types nest in external types) and
  `H_pulse_given_ext` (zero when external types nest in PULSE types),
  both in nats, `purity`, `inverse_purity`, Cramer's V, and the marginal
  entropies `H_pulse` and `H_ext` (nats).

- `by_region`:

  Per-region indices (`"within_region"` only), otherwise `NULL`.

- `types`:

  List with `pulse` and `external` data frames, one row per type and
  `basis` (fuzzy or crisp): mass, share, best match, share in the best
  match, effective number of partner types, and relation (`"1:1"`,
  `"nested"`, `"contains"` or `"mixed"`).

- `units`:

  One row per matched unit: `id`, both crisp labels, `match` (the
  external label equals the crisp best match of the unit's PULSE type),
  `support` (how strongly the fuzzy crosswalk predicts the unit's
  external label), `certainty` (row maximum of the PULSE memberships)
  and `weight`. Join it to your polygons by `id` to map disagreement.

- `by_certainty`:

  Match rate and mean support by quintile of `certainty`.

- `coverage`, `settings`:

  Matching counts and the settings used.

For a list input, a `"pulse_crosswalk_set"` with `results` (one
`pulse_crosswalk` per element) and `by_level`, a comparison table.
Compare levels on AMI, not NMI: NMI rises with the number of types.

`print.pulse_crosswalk` and `print.pulse_crosswalk_set` return `x`
invisibly.

## Details

Both typologies are turned into unit-by-type membership matrices (a
crisp label becomes a one-hot row) and every summary is derived from the
weighted joint overlap \\J = U^\top W V\\. The crisp result applies the
same formula to the hard labels of both sides; for pulseR these are the
labels stored on the object (the consensus partition at level 1), not
the argmax of the memberships.

## Interpreting fuzzy results

pulseR memberships describe position in ensemble or signature space;
they are not calibrated probabilities. The fuzzy overlap is therefore a
membership-weighted overlap, not an expected co-classification. Chance
correction has no standard form for soft contingency tables, so ARI and
AMI are reported for the crisp basis only. Read crisp AMI as the
headline and the fuzzy indices as a check on how much boundary units
change it.

## Level 2 scope

Local types are defined within regions. With `local_scope = "global"`
every region-by-type combination is its own class, so agreement includes
whatever the level 1 regions already explain. `"within_region"` computes
the indices within each region and returns their mass-weighted means,
which isolates level 2. To compare pooled local types with an external
typology, pass a `pulse_meta_types` object.

## External typologies assembled from parts

An external typology built from independently defined parts (one system
per jurisdiction, basin or survey program, each with its own labels) has
a block structure that inflates agreement, because the parts alone
already predict much of the label. Run one crosswalk per part instead,
with `min_coverage = 0`, and compare the results with
`plot_crosswalk(list(...), what = "plane")`.
