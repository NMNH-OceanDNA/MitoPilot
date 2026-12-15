auto_repeat_blocks <- function(seq, circular = FALSE, k = 20L, min_block = 50L) {
  empty <- data.frame(start = integer(), end = integer())
  seq <- toupper(seq)
  n <- nchar(seq)
  if (n < k) {
    return(empty)
  }
  if (circular) {
    seq <- paste0(seq, substr(seq, 1, k - 1))
    m <- n
  } else {
    m <- n - k + 1L
  }
  w <- substring(seq, 1:m, k:(m + k - 1L))
  ok <- grepl("^[ACGT]+$", w)
  rcw <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(w)))
  cnt <- table(w[ok])
  fwd <- as.integer(cnt[w])
  rev_n <- as.integer(cnt[rcw]) - (rcw == w)
  flag <- ok & (fwd > 1 | (!is.na(rev_n) & rev_n > 0))
  s <- which(flag)
  if (!length(s)) {
    return(empty)
  }
  run <- cumsum(c(TRUE, diff(s) >= k))
  if (circular && s[1] == 1 && s[length(s)] == n && max(run) > 1) {
    s <- c(s[run > 1], s[run == 1] + n)
    run <- cumsum(c(TRUE, diff(s) >= k))
  }
  b <- data.frame(
    start = as.integer(tapply(s, run, min)),
    end = as.integer(tapply(s, run, max)) + as.integer(k) - 1L
  )
  b[b$end - b$start + 1L >= min_block, , drop = FALSE]
}
