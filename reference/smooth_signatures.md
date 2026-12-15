# Smooth signatures over a class-similarity ground metric

Jensen-Shannon, Hellinger and every other bin-wise divergence treat
class pairs as exchangeable labels: "type 3 beside type 4" and "type 3
beside type 40" are equally different from "type 3 beside type 3". Once
the class count grows, neighborhood signatures have almost disjoint
support and every distance sits at the metric's ceiling, so any
partition of them is noise. See
[`check_signature_saturation`](https://jonjup.github.io/pulseR/reference/check_signature_saturation.md).

## Usage

``` r
smooth_signatures(
  signatures,
  class_similarity = NULL,
  region_of = NULL,
  within_region = 0.5,
  renormalise = TRUE
)
```

## Arguments

- signatures:

  Signature matrix.

- class_similarity:

  \\c \times c\\ similarity in \\\[0,1\]\\ with unit diagonal. If
  `NULL`, built from `region_of`.

- region_of:

  Integer parent region per class (from
  [`as_mosaic_input`](https://jonjup.github.io/pulseR/reference/as_mosaic_input.md)).
  Classes in the same region get similarity `within_region`; a class
  with `NA` is similar only to itself. An all-`NA` `region_of`
  (meta-types, bare matrices) is an error: pass `class_similarity`
  instead.

- within_region:

  Similarity between two local types of the same region. Default 0.5.

- renormalise:

  Renormalize rows to sum to one. Default `TRUE`.

## Value

Smoothed signature matrix, same dimensions.

## Details

Smoothing the signature over a similarity kernel on class pairs fixes
this at the source and costs one matrix product. It is a linearized
stand-in for an optimal-transport distance with the same ground cost,
without the dependency or the per-pair Sinkhorn iterations.
