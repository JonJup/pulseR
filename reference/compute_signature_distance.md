# Pairwise distance between signatures

Pairwise distance between signatures

## Usage

``` r
compute_signature_distance(
  signatures,
  method = c("js", "hellinger", "tv", "bray", "euclidean"),
  signatures_ref = NULL
)
```

## Arguments

- signatures:

  Signature matrix; complete cases only are used.

- method:

  One of

  `"js"`

  :   Square root of the Jensen-Shannon divergence (nats). A proper
      metric, ceiling \\\sqrt{\log 2}\\. The default, and what the
      method was published against.

  `"hellinger"`

  :   \\\\\sqrt p - \sqrt q\\\_2/\sqrt 2\\. A proper metric with ceiling
      1, behaving almost identically to `"js"`. Its advantage is that it
      is Euclidean distance on
      [`embed_hellinger`](https://jonjup.github.io/pulseR/reference/embed_hellinger.md)`(signatures)`,
      so k-means, CLARA, PCA and every other Euclidean tool applies
      without an \\N \times N\\ matrix.

  `"tv"`

  :   Total variation, \\\tfrac12\\p-q\\\_1\\.

  `"bray"`

  :   Bray-Curtis. On row-normalized signatures this equals total
      variation; offered because ecologists expect it.

  `"euclidean"`

  :   Plain \\L_2\\. Not a divergence; useful only as a null comparison.

- signatures_ref:

  Optional reference matrix. When supplied, returns the \\N \times R\\
  matrix of distances to those references instead of a full `dist`. This
  is what makes out-of-sample assignment cheap.

## Value

A `dist`, or a numeric matrix when `signatures_ref` is given.
