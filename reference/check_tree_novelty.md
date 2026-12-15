# Check how much each new tree adds to the ensemble

Treats every partition in the ensemble as a set of *boundary edges*:
graph edges whose two endpoints get different labels. Because ensemble
regions are contiguous (pieces of a cut spanning tree), this set
determines the partition exactly, so nothing is lost by the change of
representation. Then asks two questions, tree by tree:

- Possibility space:

  How many boundary edges does tree \\t\\ use that no earlier tree used?
  Summed up, this is an accumulation curve, read like a species
  accumulation curve with edges as species and trees as samples.

- Difference:

  How far is tree \\t\\ from the most similar earlier tree (Jaccard
  distance between boundary-edge sets)?

## Usage

``` r
check_tree_novelty(ensemble, graph)

# S3 method for class 'pulse_tree_novelty'
print(x, ...)

# S3 method for class 'pulse_tree_novelty'
plot(x, log_x = FALSE, ...)
```

## Arguments

- ensemble:

  An `"pulse_ensemble"` object or an integer label matrix (units x
  partitions), rows in vertex order of `graph`.

- graph:

  The `igraph` the ensemble was built on.

- x:

  An object of class `"pulse_tree_novelty"`.

- ...:

  Unused.

- log_x:

  Logical. Log-scale the tree axis. Default `FALSE`.

## Value

Object of class `"pulse_tree_novelty"` with `per_tree` (one row per
tree: `n_boundary`, `new_edges`, `share_new`, `nn_jaccard`), `curve`
(expected distinct edges and expected share new, by number of trees),
`summary` (`S_obs`, `S_chao2`, `coverage`, `Q1`, `Q2`) and `M`. Plot it
with [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

`print.pulse_tree_novelty` returns `x` invisibly.

`plot.pulse_tree_novelty` returns `x` invisibly.

## Details

Trees are exchangeable draws, so their order is arbitrary. The smooth
curves are therefore the exact expectation over all orderings
(incidence-based rarefaction): with \\f_e\\ the number of trees that use
edge \\e\\ and \\M\\ trees, \$\$E\[S(m)\] = \sum_e 1 - \binom{M -
f_e}{m} / \binom{M}{m}.\$\$ Points are the trees in their stored order.

`coverage` is the Chao and Jost (2012) sample coverage for incidence
data. `1 - coverage` estimates the share of the boundary edges of the
*next* tree that would be new: the direct answer to "is one more tree
worth it". `S_chao2` is the Chao2 lower bound on the number of boundary
edges the sampler can reach.

Edge counts ignore distance: a boundary moved by one unit counts as new
edges. A slowly saturating curve with a small Jaccard distance means the
trees keep jittering boundaries locally; a large Jaccard distance means
they keep proposing different regionalizations.

Cost: one pass over the edges per tree, plus a sparse \\M \times M\\
cross-product. Memory is about 12 bytes per boundary edge per tree (e.g.
300 MB for 500 trees with 50,000 boundary edges each).

## References

Chao A, Jost L (2012) Coverage-based rarefaction and extrapolation.
*Ecology* 93: 2533–2547.
