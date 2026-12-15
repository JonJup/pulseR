# Consensus Regions from Ensemble Memberships (salso + piece composition)

Finds a hard consensus partition of the \\N\\ units into `k` regions by
minimizing expected variation of information over the ensemble with
salso, then derives graded memberships \\\Pi\\ from the regional
composition of each unit's ensemble pieces.

## Usage

``` r
compute_consensus(
  ensemble,
  final_regions,
  graph = NULL,
  large_n_threshold = 20000,
  sample_size = 5000L,
  refine_iter = 10L,
  enforce_contiguity = !is.null(graph),
  refine_boundary = !is.null(graph),
  min_size = 5,
  n_runs = 16L,
  n_cores = 1L,
  verbose = TRUE
)

# S3 method for class 'pulse_consensus'
print(x, ...)
```

## Arguments

- ensemble:

  An `"pulse_ensemble"` object or a bare integer matrix (\\N \times
  M\\).

- final_regions:

  Integer, number of consensus regions \\k\\, \\2 \le k \< N\\.

- graph:

  The parent `igraph`; needed for contiguity enforcement.

- large_n_threshold:

  Above this \\N\\, use the sampled path.

- sample_size:

  Units passed to salso on the sampled path.

- refine_iter:

  Maximum rounds of single-unit moves on the VI loss (sampled path
  only). Each round starts from a full loss-gap pass.

- enforce_contiguity:

  Logical. Reattach fragments so every region is a single connected
  component of `graph`.

- refine_boundary:

  Logical. After contiguity repair, move boundary units to an adjacent
  region when that lowers the within-region sum of squares of
  `graph_attr(graph, "env")`, never disconnecting a region or shrinking
  it below `min_size`. Default `!is.null(graph)`. Needs the environment
  matrix stored by
  [`add_edge_weight`](https://jonjup.github.io/pulseR/reference/add_edge_weight.md)
  or [`set_env`](https://jonjup.github.io/pulseR/reference/set_env.md).
  Not to be confused with `refine_iter`, which counts single-unit loss
  moves on the sampled path.

- min_size:

  Integer \\\ge 1\\. Smallest region size the boundary refinement may
  leave. Default 5.

- n_runs, n_cores:

  Passed to
  [`salso::salso()`](https://rdrr.io/pkg/salso/man/salso.html).

- verbose:

  Logical.

- x:

  An object of class `"pulse_consensus"`.

- ...:

  Further arguments passed to or from other methods (unused).

## Value

A `"pulse_consensus"` object with

- `memberships`:

  \\N \times k\\ matrix \\\Pi\\; rows sum to 1; rows of units with
  `pi_support == 0` are filled from graph neighbors (see Details).

- `hard_labels`:

  Final labels (after contiguity repair).

- `certainty`:

  \\\Pi\_{i, \mathrm{hard}\_i}\\.

- `margin`:

  Best minus second-best entry of \\\Pi\\.

- `entropy`:

  Row entropy of \\\Pi\\, normalized by \\\log k\\.

- `pi_support`:

  \\M_i\\, partitions in which \\i\\ had a piece-mate.

- `cohesion`:

  Raw \\A\\; not a probability.

- `silhouette`, `avg_sil_width`:

  Co-association silhouette, from cohesion.

- `expected_vi`, `region_coassoc`:

  Mean VI(draw, consensus); \\k \times k\\ mean co-association.

- `salso_a`:

  The generalized-VI parameter \\a\\ salso settled on (on the sample, if
  sampled).

- `expected_loss`:

  Generalized VI of the final labels at `salso_a`, per unit, in bits.

- `loss_gap`, `loss_alt`:

  Change in total loss (bits) if the unit alone moved to `loss_alt`;
  negative means a single move would lower the loss.

- `label_step`:

  Factor: last step that changed the label (salso, merge, assign,
  refine, contiguity).

- `salso_info`, `refine_info`:

  salso's own fit summary; on the sampled path, VI-move convergence and
  per-round log (else `NULL`).

plus `k`, `sampled`, `n_eff`, `n_members`, `ensemble_meta`.

`print.pulse_consensus` returns `x` invisibly.

## Details

VI is a metric on partitions, so the consensus is the partition closest
to the ensemble on average (Wade and Ghahramani 2018; Dahl, Johnson and
Mueller 2022). It needs no distance matrix between units and no choice
of a clustering algorithm for that matrix.

**Memberships \\\Pi\\.** For each ensemble partition \\t\\, take the
share of unit \\i\\'s piece-mates (the other units in its piece) that
belong to each consensus region, then average over partitions:
\$\$\Pi\_{ik} = \frac{1}{M_i} \sum_t \frac{\\\\\text{piece-mates of } i
\text{ in region } k\\} {\\\\\text{piece-mates of } i\\},\$\$ where
\\M_i\\ (returned as `pi_support`) counts the partitions in which \\i\\
has at least one piece-mate. Rows sum to 1 by construction, there is no
tuning parameter, and a boundary unit whose pieces fall half into each
of two regions gets 0.5 and 0.5 whatever the region sizes. Units with
\\M_i = 0\\ are filled from graph neighbors (see compute_consensus()
Details).

**Cohesion.** Let \\c\_{im}\\ be the fraction of ensemble partitions in
which \\i\\ and \\m\\ share a piece. The *cohesion* of \\i\\ to region
\\j\\ is \$\$A\_{ij} = \frac{1}{\|C_j \setminus \\i\\\|} \sum\_{m \in
C_j,\\ m \ne i} c\_{im}.\$\$ Rows do not sum to one and keep the
absolute level of co-association, so cohesion answers "is there
structure here at all?" rather than "which region?". Because a piece
holds about \\N/R\\ units, cohesion shrinks roughly as one over the
region size; do not row-normalize it into memberships, which would favor
small regions.

**Order of operations.** salso (plus merging and, above
`large_n_threshold`, cohesion-based refinement), then contiguity repair
guided by \\\Pi\\ of the unrepaired labels, then \\\Pi\\ and every
per-unit summary recomputed on the final, repaired labels. Repair uses
\\\Pi\\ rather than cohesion because regrowth compares scores across
regions, where cohesion favors small regions.

Everything is done through sparse indicator products and never
materializes the \\N \times N\\ similarity matrix.
