test_that("singleton peeling reaches a unique fixed point regardless of order", {
  # (u4,p3) is a singleton unit; peeling it orphans p3, which orphans (u3,p1)
  u <- c(1L, 1L, 2L, 2L, 3L, 3L, 4L)
  p <- c(1L, 2L, 1L, 2L, 1L, 3L, 3L)
  keep <- singleton_fixpoint(list(u, p), rep(TRUE, 7L))
  expect_identical(keep, c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))

  # starting from a partially-peeled state must reach the same fixed point
  step <- rep(TRUE, 7L); step[7] <- FALSE
  expect_identical(singleton_fixpoint(list(u, p), step), keep)
  step2 <- rep(TRUE, 7L); step2[6] <- FALSE
  expect_identical(singleton_fixpoint(list(u, p), step2), keep)
})

test_that("a clean balanced panel identifies every treated row", {
  d <- expand.grid(unit = 1:6, tix = 1:6)
  adopt <- c(4, 4, 5, 5, Inf, Inf)
  d$treat <- d$tix >= adopt[d$unit]
  s <- med2s_sample(d$unit, d$tix, !d$treat)
  expect_true(all(s$identified[d$treat]))
  expect_equal(sum(s$dropped), 0L)
})

test_that("always-treated units drop out (unit absent from the fit graph)", {
  d <- expand.grid(unit = 1:5, tix = 1:5)
  adopt <- c(1, 3, 3, 4, Inf)          # unit 1 treated from the first period
  d$treat <- d$tix >= adopt[d$unit]
  s <- med2s_sample(d$unit, d$tix, !d$treat, keep_singletons = TRUE)
  expect_false(any(s$identified[d$unit == 1L]))
  expect_true(is.na(s$unit_comp[1]))
  expect_equal(unname(s$dropped["unit_absent"]), 5L)
})

test_that("fully-treated periods drop out (period absent from the fit graph)", {
  d <- expand.grid(unit = 1:4, tix = 1:4)
  d$treat <- d$tix >= 2                # every unit treated from period 2
  s <- med2s_sample(d$unit, d$tix, !d$treat, keep_singletons = TRUE)
  expect_false(any(s$identified[d$treat]))
  expect_true(all(is.na(s$time_comp[2:4])))
  expect_equal(unname(s$dropped["time_absent"]), sum(d$treat))
})

test_that("a treated row spanning two components is not identified", {
  # units 1-2 observed only in periods 1-2; units 3-4 only in periods 3-4.
  # Two components: {u1,u2,p1,p2} and {u3,u4,p3,p4}.
  d <- data.frame(
    unit  = c(1L,1L, 2L,2L, 3L,3L, 4L,4L, 3L),
    tix   = c(1L,2L, 1L,2L, 3L,4L, 3L,4L, 2L),
    treat = c(rep(FALSE, 5L), TRUE, FALSE, FALSE, TRUE)
  )
  s <- med2s_sample(d$unit, d$tix, !d$treat, keep_singletons = TRUE)

  # both components are populated, so nothing is "absent" ...
  expect_false(any(is.na(s$unit_comp)))
  expect_false(any(is.na(s$time_comp)))
  expect_true(s$unit_comp[1] != s$unit_comp[3])

  # row 6 = (u3,p4): same component, identified
  expect_true(s$identified[6])
  # row 9 = (u3,p2): unit in component B, period in component A
  expect_false(s$identified[9])
  expect_equal(unname(s$dropped["disconnected"]), 1L)
})

test_that("keep_singletons changes both the fit sample and the identified set", {
  # unit 3 has exactly one untreated row; units 4-5 are never treated so
  # period 3 stays populated after peeling.
  d <- expand.grid(unit = 1:5, tix = 1:3)
  d$treat <- d$unit <= 3L & d$tix == 3L
  d <- d[!(d$unit == 3L & d$tix == 2L), ]     # unit 3 keeps only (3,1) untreated
  d$unit <- as.integer(d$unit); d$tix <- as.integer(d$tix)
  tr3 <- which(d$unit == 3L & d$tix == 3L)
  u3pre <- which(d$unit == 3L & d$tix == 1L)

  drop <- med2s_sample(d$unit, d$tix, !d$treat, keep_singletons = FALSE)
  keep <- med2s_sample(d$unit, d$tix, !d$treat, keep_singletons = TRUE)

  expect_false(drop$keep_fit[u3pre])   # unit 3's lone untreated row is peeled
  expect_false(drop$identified[tr3])   # so its treated row leaves T* as well
  expect_true(keep$keep_fit[u3pre])
  expect_true(keep$identified[tr3])
  expect_equal(unname(drop$dropped["singleton"]), 1L)

  # units 1-2 are unaffected by the choice
  other <- which(d$unit <= 2L & d$tix == 3L)
  expect_true(all(drop$identified[other]))
  expect_true(all(keep$identified[other]))
})

test_that("period grid check warns only on a panel-wide hole", {
  expect_silent(check_period_grid(rep(2000:2005, each = 3)))
  # one unit missing a period: the grid is still regular
  expect_silent(check_period_grid(c(rep(2000:2005, 2), 2000, 2001, 2003, 2004, 2005)))
  # a period missing panel-wide
  expect_warning(check_period_grid(rep(c(2000:2003, 2005:2006), each = 3)),
                 "irregular period grid")
})
