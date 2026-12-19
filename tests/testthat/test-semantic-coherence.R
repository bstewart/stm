test_that("semantic coherence uses the word ranking within each topic", {
  docs <- list(rbind(1:2, 1L), matrix(1L, 2), matrix(1L, 2), matrix(1L, 2))
  beta <- rbind(c(.8, .2), c(.2, .8))
  model <- structure(list(beta = list(logbeta = list(log(beta))),
                          settings = list(dim = list(V = 2L))), class = "STM")

  # The first-ranked word occurs in four documents for topic 1 and one for topic 2.
  expected <- c(log(1.01 / 4.01), 0)
  expect_equal(semanticCoherence(model, docs, M = 2), expected)
  model$beta$logbeta[[1]] <- log(beta[2:1, ])
  expect_equal(semanticCoherence(model, docs, M = 2), rev(expected))
})
