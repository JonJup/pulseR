test_that("null_trend holds the leading Moran patterns fixed", {
        g <- igraph::make_lattice(c(10, 10))
        U <- pulseR:::.moran_basis(pulseR:::.unit_adjacency(g))
        X <- cbind(3 * U[, 1] + 1, U[, 2] - 2)        # pure trend in the first two patterns
        set.seed(1)
        expect_equal(unname(pulseR:::.spectral_randomise(X, U, 2L)), unname(X))
        set.seed(1)
        Y <- pulseR:::.spectral_randomise(X, U, 0L)
        expect_equal(colMeans(Y), colMeans(X))
        expect_equal(apply(Y, 2, sd), apply(X, 2, sd))
        expect_error(pulseR:::.check_null_trend(-1, 99), "null_trend")
        expect_error(pulseR:::.check_null_trend(99, 99), "null_trend")
})