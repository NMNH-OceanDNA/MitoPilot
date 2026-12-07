test_that("top_similar_hits keeps the n most similar hits, best first", {
  q <- "MKTLLAVFFSWGHEDRKNPQYC"
  hits <- data.frame(
    acc = c("far", "self", "near", "mid"), eval = 0,
    target = c("MKAAAAAAASWGHEDAAAPQYC", q, "MKTLLAVFFSWGHEDRKNPQYA", "MKTLLAVAASWGHEDRKNAAYC")
  )
  out <- top_similar_hits(hits, q, 3)
  expect_equal(out$acc, c("self", "near", "mid"))
  expect_equal(out$similarity[1], 100)
  expect_equal(names(out), c("acc", "eval", "pctid", "similarity", "gap_leading", "gap_trailing", "target"))
  expect_equal(nrow(top_similar_hits(hits[0, ], q, 3)), 0)
})

test_that("display-only hits are appended and ignored by strict_hits", {
  strict <- data.frame(acc = "a", eval = 0, similarity = 99, target = "MK")
  wide <- data.frame(acc = c("a", "b", "c", "d"), eval = 0, similarity = c(99, 95, 90, 80), target = "MK")
  out <- add_display_hits(strict, wide, 3)
  expect_equal(out$acc, c("a", "b", "c"))
  expect_equal(out$display_only, c(FALSE, TRUE, TRUE))
  # survives the JSON round trip the pipeline uses
  back <- json_parse(json_string(out), TRUE)
  expect_equal(strict_hits(back)$acc, "a")
  expect_false("display_only" %in% names(strict_hits(back)))
  # hits saved before this change have no flag and pass through unchanged
  expect_equal(strict_hits(strict), strict)
  expect_equal(nrow(add_display_hits(strict[0, ], wide, 3)), 0)
})
