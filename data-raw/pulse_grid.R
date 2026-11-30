set.seed(42)
nx <- 20
ny <- 15                                   # 300 cells, 105/90/105 per region
bb <- sf::st_bbox(c(xmin = 0, ymin = 0, xmax = nx * 1000, ymax = ny * 1000),
                  crs = sf::st_crs(3035))            # 1 km cells, ETRS89-LAEA
g  <- sf::st_make_grid(sf::st_as_sfc(bb), n = c(nx, ny))
xy <- sf::st_coordinates(sf::st_centroid(g)) / 1000  # back to cell units

# Level 1: three contigplot(pulse_grid["prec"])uous vertical strips
region <- cut(xy[, 1], c(0, 7, 13, 20), labels = FALSE)

# Level 2: two local types, as horizontal bands. The band boundary moves by
# region, so type B covers ~20% / 50% / 80% of regions 1 / 2 / 3 (mosaic signal).
band_cut <- c(12, 7.5, 3)[region]
local    <- ifelse(xy[, 2] < band_cut, 1L, 2L)

pulse_grid <- sf::st_sf(
        ID          = seq_along(g),
        temp        = c(4, 9, 14)[region] + rnorm(length(g), sd = 0.8),  # region signal
        prec        = c(600, 900)[local]  + rnorm(length(g), sd = 40),   # local signal
        true_region = region,
        true_local  = local,
        geometry    = g
)
usethis::use_data(pulse_grid, compress = "xz", overwrite = TRUE)