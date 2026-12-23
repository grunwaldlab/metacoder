library(metacoder)
library(testthat)
context("NCBI sampling")

test_that("temporary NCBI errors are retried", {
  for (msg in c("Too Many Requests (HTTP 429)", "Bad Gateway (HTTP 502)",
                "'names' attribute [3] must be the same length as the vector [0]")) {
    calls <- 0
    query <- function() {
      calls <<- calls + 1
      if (calls < 3) stop(msg)
      "result"
    }
    expect_message(result <- metacoder:::ncbi_retry(query(), wait = 0), "Trying again")
    expect_equal(result, "result")
    expect_equal(calls, 3)
  }
})

test_that("retries stop after the maximum number of tries", {
  calls <- 0
  query <- function() {
    calls <<- calls + 1
    stop("Too Many Requests (HTTP 429)")
  }
  expect_error(suppressMessages(metacoder:::ncbi_retry(query(), max_tries = 3, wait = 0)), "HTTP 429")
  expect_equal(calls, 3)
})

test_that("other errors are not retried and NULL results are returned", {
  calls <- 0
  query <- function() {
    calls <<- calls + 1
    stop("Bad Request (HTTP 400)")
  }
  expect_error(metacoder:::ncbi_retry(query(), wait = 0), "HTTP 400")
  expect_equal(calls, 1)
  expect_null(metacoder:::ncbi_retry(NULL))
})

test_that("pause depends on having an NCBI API key", {
  old <- Sys.getenv("ENTREZ_KEY", NA)
  on.exit(if (is.na(old)) Sys.unsetenv("ENTREZ_KEY") else Sys.setenv(ENTREZ_KEY = old))
  Sys.unsetenv("ENTREZ_KEY")
  expect_gt(metacoder:::ncbi_pause(), 1 / 3)
  Sys.setenv(ENTREZ_KEY = "x")
  expect_gt(metacoder:::ncbi_pause(), 1 / 10)
  expect_lt(metacoder:::ncbi_pause(), 1 / 3)
})
