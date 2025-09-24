# q(save = "no")
cat("\n\n-------------------- pde --------------------")
rm(list = ls())
pkg <- c("ddModel")
suppressPackageStartupMessages(tmp <- sapply(pkg, require, character.only = TRUE))
cat("\nWorking directory: ", getwd(), "\n")

# /* p_vector, passing also RT and precision

#      * 0  1   2   3   4   5   6  7   8   9
#      * a  v  zr   d  sz  sv  t0 st0  s   precision
#      */

# test-pde.R
# Unit tests for pfastdm vs rtdists::pdiffusion


# Helper: sorted parameter vector
make_pvector <- function(...) {
    params <- c(...)
    params[sort(names(params))]
}

# Common RT grid
RT <- seq(0.1, 1.2, 0.01)

test_that("pfastdm matches pdiffusion with no variability", {
    pvec <- make_pvector(
        a = 1, v = 1.5, zr = 0.5, d = 0,
        sz = 0.0, sv = 0.0, t0 = 0.15, st0 = 0,
        s = 1, precision = 3
    )

    res0 <- pfastdm(RT, pvec)
    res1 <- pdiffusion(RT,
        a = 1, v = 1.5, t0 = 0.15,
        sz = 0.0, sv = 0.0, st0 = 0,
        s = 1, precision = 3,
        response = "lower"
    )

    expect_equal(res0, res1, tolerance = 1e-6)
})

test_that("pfastdm matches pdiffusion with sz > 0", {
    pvec <- make_pvector(
        a = 1, v = 1.5, z = 0.5, d = 0,
        sz = 0.1, sv = 0.0, t0 = 0.15, st0 = 0,
        s = 1, precision = 3
    )

    res0 <- pfastdm(RT, pvec)
    res1 <- pdiffusion(RT,
        a = 1, v = 1.5, t0 = 0.15,
        sz = 0.1, sv = 0.0, st0 = 0,
        s = 1, precision = 3,
        response = "lower"
    )

    expect_equal(res0, res1, tolerance = 1e-6)
})

test_that("pfastdm matches pdiffusion with sz and sv > 0", {
    pvec <- make_pvector(
        a = 1, v = 1.5, zr = 0.5, d = 0,
        sz = 0.1, sv = 0.1, t0 = 0.15, st0 = 0,
        s = 1, precision = 3
    )

    res0 <- pfastdm(RT, pvec)
    res1 <- pdiffusion(RT,
        a = 1, v = 1.5, t0 = 0.15,
        sz = 0.1, sv = 0.1, st0 = 0,
        s = 1, precision = 3,
        response = "lower"
    )

    expect_equal(res0, res1, tolerance = 1e-6)
})

test_that("pfastdm matches pdiffusion with sz, sv, and st0 > 0", {
    sz <- 0.05
    sv <- 0.01
    st0 <- 0.001

    pvec <- make_pvector(
        a = 1, v = 1.5, zr = 0.5, d = 0,
        sz = sz, sv = sv, t0 = 0.15, st0 = st0,
        s = 1, precision = 3
    )

    res0 <- pfastdm(RT, pvec, is_lower = TRUE)
    res1 <- pdiffusion(RT,
        a = 1, v = 1.5, t0 = 0.15,
        sz = sz, sv = sv, st0 = st0,
        s = 1, precision = 3,
        response = "lower"
    )

    expect_equal(res0, res1, tolerance = 1e-6)
})



test_that("pfastdm matches pdiffusion with sz, sv, st0 > 0 at upper boundary", {
    sz <- 0.05
    sv <- 0.01
    st0 <- 0.001

    pvec <- make_pvector(
        a = 1, v = 1.5, zr = 0.5, d = 0,
        sz = sz, sv = sv, t0 = 0.15, st0 = st0,
        s = 1, precision = 3
    )

    RT <- seq(0.001, 1.2, 0.001)
    res0 <- pfastdm(RT, pvec, is_lower = FALSE)
    res1 <- pdiffusion(RT,
        a = 1, v = 1.5, t0 = 0.15,
        sz = sz, sv = sv, st0 = st0,
        s = 1, precision = 3,
        response = "upper"
    )

    expect_equal(res0, res1, tolerance = 1e-6)
})
