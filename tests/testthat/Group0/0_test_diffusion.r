# q(save = "no")
cat("\n\n-------------------- g_plus --------------------")
rm(list = ls())
pkg <- c("ddModel", "testthat", "rtdists")
suppressPackageStartupMessages(tmp <- sapply(pkg, require, character.only = TRUE))
cat("\nWorking directory: ", getwd(), "\n")

# /* p_vector, passing also RT and precision
#      * 0  1   2   3   4   5   6  7   8   9
#      * a  v  zr   d  sz  sv  t0 st0  s   precision
#      */

# test-diffusion.R
# Unit tests for dfastdm vs rtdists::ddiffusion


# Helper to construct sorted parameter vectors
make_pvector <- function(...) {
    params <- c(...)
    params[sort(names(params))]
}

test_that("Lower boundary matches rtdists::ddiffusion", {
    pvec <- make_pvector(
        a = 1, v = 1.5, z = 0.5, d = 0,
        sz = 0, sv = 0, t0 = 0.15, st0 = 0, s = 1, precision = 3
    )
    x <- seq(0, 3, length.out = 100)

    res0 <- dfastdm(x, pvec, is_lower = TRUE)
    res1 <- ddiffusion(x, a = 1, v = 1.5, t0 = 0.15, response = "lower")

    expect_equal(res0, res1, tolerance = 1e-6)
})

test_that("Upper boundary with sv > 0", {
    pvec <- make_pvector(
        a = 1, v = 1.5, z = 0.5, d = 0,
        sz = 0, sv = 0.1, t0 = 0.15, st0 = 0, s = 1, precision = 3
    )
    x <- seq(0, 3, length.out = 100)

    res0 <- dfastdm(x, pvec, is_lower = FALSE)
    res1 <- ddiffusion(x,
        a = 1, v = 1.5, t0 = 0.15, sz = 0, sv = 0.1,
        response = "upper"
    )

    expect_equal(res0, res1, tolerance = 1e-6)
})

test_that("Single RT lower boundary", {
    pvec <- make_pvector(
        a = 1, v = 1.5, z = 0.5, d = 0,
        sz = 0, sv = 0, t0 = 0.15, st0 = 0,
        s = 1, precision = 3
    )
    RT <- 0.55

    res0 <- dfastdm(RT, pvec)
    res1 <- ddiffusion(RT, a = 1, v = 1.5, t0 = 0.15, response = "lower")

    expect_equal(res0, res1, tolerance = 1e-6)
})

test_that("Upper boundary sequence of RT", {
    pvec <- make_pvector(
        a = 1, v = 1.5, z = 0.5, d = 0,
        sz = 0, sv = 0, t0 = 0.15, st0 = 0,
        s = 1, precision = 3
    )
    RT <- seq(0.001, 1.2, 0.001)

    res0 <- dfastdm(RT, pvec, is_lower = FALSE)
    res1 <- ddiffusion(RT, a = 1, v = 1.5, t0 = 0.15, sz = 0, response = "upper")

    expect_equal(res0, res1, tolerance = 1e-6)
})

test_that("Upper boundary with sv != 0", {
    pvec <- make_pvector(
        a = 1, v = 1.5, z = 0.5, d = 0,
        sz = 0, sv = 0.1, t0 = 0.15, st0 = 0,
        s = 1, precision = 3
    )
    RT <- seq(0.001, 1.2, 0.001)

    res0 <- dfastdm(RT, pvec, is_lower = FALSE)
    res1 <- ddiffusion(RT, a = 1, v = 1.5, t0 = 0.15, sz = 0, sv = 0.1, st0 = 0, response = "upper")

    expect_equal(res0, res1, tolerance = 1e-6)
})

test_that("Lower boundary with szr", {
    pvec <- make_pvector(
        a = 1, v = 1.5, zr = 0.5, d = 0,
        szr = 0.5, sv = 0, t0 = 0.15, st0 = 0,
        s = 1, precision = 3
    )
    RT <- seq(0.001, 1.2, 0.001)

    res0 <- dfastdm(RT, pvec)
    res1 <- ddiffusion(RT, a = 1, v = 1.5, t0 = 0.15, sz = 0.5, response = "lower")

    expect_equal(res0, res1, tolerance = 1e-6)
})

test_that("Lower boundary with szr and sv", {
    pvec <- make_pvector(
        a = 1, v = 1.5, zr = 0.5, d = 0,
        szr = 0.5, sv = 0.1, t0 = 0.15, st0 = 0,
        s = 1, precision = 3
    )
    RT <- seq(0.001, 1.2, 0.001)

    res0 <- dfastdm(RT, pvec)
    res1 <- ddiffusion(RT, a = 1, v = 1.5, t0 = 0.15, sz = 0.5, sv = 0.1, response = "lower")

    expect_equal(res0, res1, tolerance = 1e-6)
})

test_that("Lower boundary with szr, sv, and st0", {
    pvec <- make_pvector(
        a = 1, v = 1.5, zr = 0.5, d = 0,
        szr = 0.5, sv = 0.1, t0 = 0.15, st0 = 0.1,
        s = 1, precision = 3
    )
    RT <- seq(0.001, 1.2, 0.001)

    res0 <- dfastdm(RT, pvec)
    res1 <- ddiffusion(RT,
        a = 1, v = 1.5, t0 = 0.15, sz = 0.5, sv = 0.1,
        st0 = 0.1, response = "lower"
    )

    expect_equal(res0, res1, tolerance = 1e-6)
})

test_that("Lower boundary with all variability parameters nonzero", {
    pvec <- make_pvector(
        a = 1, v = 1.5, zr = 0.5, d = 0,
        szr = 0.1, sv = 0.1, t0 = 0.15, st0 = 0.1,
        s = 1, precision = 3
    )
    RT <- seq(0.001, 1.2, 0.001)

    res0 <- dfastdm(RT, pvec)
    res1 <- ddiffusion(RT,
        a = 1, v = 1.5, t0 = 0.15, sz = 0.1, sv = 0.1,
        st0 = 0.1, response = "lower"
    )

    expect_equal(res0, res1, tolerance = 1e-6)
})
