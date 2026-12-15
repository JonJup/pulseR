# Fade a color toward neutral in proportion to confidence

Hue carries the class, chroma carries the confidence. A unit the
ensemble never settled on comes out near-gray, which is the honest
rendering for a probabilistic typology and makes transition zones
visible without a second panel.

## Usage

``` r
fade_by_confidence(cols, w, floor = 0.12, to_l = 88)
```

## Arguments

- cols:

  Character vector of hex colors.

- w:

  Numeric confidence in `[0, 1]`, same length.

- floor:

  Numeric. Chroma retained at `w = 0`, as a fraction.

- to_l:

  Numeric. Luminance the fully-uncertain end moves toward.

## Value

Character vector of hex colors.
