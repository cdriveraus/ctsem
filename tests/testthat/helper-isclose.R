# The comparison test_isclose() made before it was deprecated, under its old
# name for the tests that use it. New tests use expect_equal().
test_isclose <- function(..., tol = 1e-8) .ctIsClose(..., tol = tol)
