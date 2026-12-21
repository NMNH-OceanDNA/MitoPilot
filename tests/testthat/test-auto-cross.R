cross_cols <- c("ID", "path_a", "scaffold_a", "path_b", "scaffold_b", "block", "len_a", "len_b",
                "a_start", "a_end", "b_start", "b_end", "strand", "matches", "cs", "time_stamp")

test_that("new databases carry the auto_cross table", {
  con <- DBI::dbConnect(RSQLite::SQLite(), auto_test_db(withr::local_tempdir()))
  on.exit(DBI::dbDisconnect(con))
  expect_equal(DBI::dbListFields(con, "auto_cross"), cross_cols)
  expect_length(schema_gaps(con), 0L)
})

test_that("backwards_compatibility restores a missing auto_cross table", {
  d <- withr::local_tempdir()
  db <- auto_test_db(d)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  DBI::dbExecute(con, "DROP TABLE auto_cross")
  expect_true(any(grepl("auto_cross", schema_gaps(con))))
  DBI::dbDisconnect(con)
  writeLines(paste0("process.container = 'macguigand/mitopilot:",
                    utils::packageVersion("MitoPilot"), "'"), file.path(d, ".config"))
  suppressMessages(backwards_compatibility(path = d, update_config = FALSE))
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con))
  expect_equal(DBI::dbListFields(con, "auto_cross"), cross_cols)
  expect_length(schema_gaps(con), 0L)
})

test_that("the pick clears the sample's auto_cross rows only", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "INSERT INTO auto_cross VALUES
    ('S2', 101, 1, 201, 1, 1, 100, 100, 1, 100, 1, 100, '+', 100, '', NULL),
    ('S1', 1, 1, 2, 1, 1, 100, 100, 1, 100, 1, 100, '+', 100, '', NULL)")
  expect_true(auto_pick_candidate(f$con, f$out, "S2", "mf"))
  expect_equal(DBI::dbGetQuery(f$con, "SELECT ID FROM auto_cross")$ID, "S1")
})

cross_paf <- c(
  "SRR21844202.101.1\t19332\t0\t12916\t+\tSRR21844202.301.1\t25702\t141\t13057\t12914\t12916\t0\tcs:Z::5000*ga:7000*ct:914",
  "SRR21844202.101.1\t19332\t0\t12826\t-\tSRR21844202.201.1\t12992\t0\t12826\t12826\t12826\t0\tcs:Z::12826",
  "SRR21844202.101.1\t19332\t18537\t19307\t-\tSRR21844202.201.1\t12992\t0\t770\t770\t770\t0\tcs:Z::770"
)
cross_lens <- c(SRR21844202.101.1 = 19332L, SRR21844202.201.1 = 12992L, SRR21844202.301.1 = 12851L)

test_that("auto_cross_parse reads blocks and undoes target doubling", {
  x <- auto_cross_parse(cross_paf, cross_lens)
  expect_equal(nrow(x), 3)
  r <- x[x$path_b == 301, ]
  expect_equal(c(r$len_a, r$len_b, r$a_start, r$a_end, r$b_start, r$b_end), c(19332, 12851, 1, 12916, 142, 13057))
  expect_equal(r$cs, ":5000*ga:7000*ct:914")
  expect_equal(r$matches, 12914)
  expect_equal(x$block[x$path_b == 201], 1:2)
  expect_equal(x$strand[x$path_b == 201], c("-", "-"))
  expect_equal(x$path_a, rep(101L, 3))
  expect_equal(x$scaffold_b, rep(1L, 3))
})

test_that("a block starting in the second copy of a doubled target is shifted back", {
  line <- "S.1.1\t5000\t0\t100\t+\tS.2.1\t2000\t1010\t1110\t100\t100\t0\tcs:Z::100"
  x <- auto_cross_parse(line, c(S.1.1 = 5000L, S.2.1 = 1000L))
  expect_equal(c(x$len_b, x$b_start, x$b_end), c(1000, 11, 110))
  line <- "S.1.1\t5000\t0\t100\t+\tS.2.1\t2000\t990\t1090\t100\t100\t0\tcs:Z::100"
  x <- auto_cross_parse(line, c(S.1.1 = 5000L, S.2.1 = 1000L))
  expect_equal(c(x$b_start, x$b_end), c(991, 1090))
})

test_that("self matches are dropped and an empty input gives a zero-row frame with all columns", {
  self <- "S.1.1\t5000\t0\t100\t+\tS.1.1\t5000\t0\t100\t100\t100\t0\tcs:Z::100"
  x <- auto_cross_parse(self, c(S.1.1 = 5000L))
  expect_equal(nrow(x), 0)
  y <- auto_cross_parse(character(), cross_lens)
  expect_equal(nrow(y), 0)
  expect_equal(names(y), setdiff(cross_cols, c("ID", "time_stamp")))
  expect_equal(names(x), names(y))
})

test_that("compute_auto_cross writes a header-only file for one piece", {
  d <- withr::local_tempdir()
  fa <- file.path(d, "a.fasta")
  writeLines(c(">S.1.1 circular", "ACGTACGTAC"), fa)
  out <- file.path(d, "o.csv")
  compute_auto_cross(fa, out)
  expect_equal(nrow(read.csv(out)), 0)
  expect_true(all(c("path_a", "cs") %in% names(read.csv(out))))
})

cross_roles <- function(records) {
  d <- withr::local_tempdir(.local_envir = parent.frame())
  fa <- file.path(d, "a.fasta")
  writeLines(records, fa)
  log <- file.path(d, "log.txt")
  fake <- file.path(d, "fake.sh")
  writeLines(c("#!/bin/sh",
               "tgt=$(eval echo \\${$(($# - 1))})",
               "qry=$(eval echo \\${$#})",
               paste0("echo \"$(grep '>' \"$qry\" | tr -d '>') $(grep '>' \"$tgt\" | tr -d '>') $(grep -v '>' \"$tgt\" | tr -d '\\n' | wc -c) $*\" >> ", log)), fake)
  Sys.chmod(fake, "755")
  compute_auto_cross(fa, file.path(d, "o.csv"), minimap2 = fake)
  l <- strsplit(readLines(log), " ")
  data.frame(q = vapply(l, `[`, "", 1), t = vapply(l, `[`, "", 2),
             tlen = as.integer(vapply(l, `[`, "", 3)),
             args = vapply(l, function(x) paste(x[-(1:3)], collapse = " "), ""))
}

test_that("a linear piece is the query and a circular piece the doubled target, whatever the order", {
  x <- cross_roles(c(">S.1.1 linear", "ACGTACGTACGG", ">S.2.1 circular", "ACGTACGTAC"))
  expect_equal(c(x$q, x$t, x$tlen), c("S.1.1", "S.2.1", 20))
  x <- cross_roles(c(">S.1.1 circular", "ACGTACGTAC", ">S.2.1 linear", "ACGTACGTACGG"))
  expect_equal(c(x$q, x$t, x$tlen), c("S.2.1", "S.1.1", 20))
})

test_that("of two circular pieces the longer is the doubled target, the later one when equal", {
  x <- cross_roles(c(">S.1.1 circular", "ACGTACGTACGG", ">S.2.1 circular", "ACGTACGTAC"))
  expect_equal(c(x$q, x$t, x$tlen), c("S.2.1", "S.1.1", 24))
  x <- cross_roles(c(">S.1.1 circular", "ACGTACGTAC", ">S.2.1 circular", "ACGTACGTACGG"))
  expect_equal(c(x$q, x$t, x$tlen), c("S.1.1", "S.2.1", 24))
  x <- cross_roles(c(">S.1.1 circular", "ACGTACGTAC", ">S.2.1 circular", "ACGTACGTAC"))
  expect_equal(c(x$q, x$t, x$tlen), c("S.1.1", "S.2.1", 20))
})

test_that("two linear pieces keep sort order, undoubled", {
  x <- cross_roles(c(">S.2.1 linear", "ACGTACGTAC", ">S.1.1 linear", "ACGTACGTACGG"))
  expect_equal(c(x$q, x$t, x$tlen), c("S.1.1", "S.2.1", 10))
})

test_that("compute_auto_cross runs one minimap2 call per pair", {
  x <- cross_roles(c(">S.2.1 circular", "ACGTACGTAC", ">S.1.1 linear", "ACGTACGTACGG", ">S.3.1 linear", "ACGT"))
  expect_equal(nrow(x), 3)
  expect_true(all(grepl("-x asm5 -c --cs --secondary=no", x$args, fixed = TRUE)))
  expect_equal(sort(paste(x$q, x$t)), sort(c("S.1.1 S.2.1", "S.3.1 S.2.1", "S.1.1 S.3.1")))
  expect_equal(x$tlen[x$t == "S.2.1"], c(20L, 20L))
})

test_that("compute_auto_cross errors and writes nothing when minimap2 fails", {
  d <- withr::local_tempdir()
  fa <- file.path(d, "a.fasta")
  writeLines(c(">S.1.1 linear", "ACGTACGTAC", ">S.2.1 linear", "ACGTACGTAC"), fa)
  fake <- file.path(d, "fake.sh")
  writeLines(c("#!/bin/sh", "printf 'S.1.1\\t10\\t0\\t10\\t+\\tS.2.1\\t10\\t0\\t10\\t10\\t10\\t0\\tcs:Z::10\\n'", "exit 1"), fake)
  Sys.chmod(fake, "755")
  out <- file.path(d, "o.csv")
  expect_error(compute_auto_cross(fa, out, minimap2 = fake), "minimap2 failed")
  expect_false(file.exists(out))
})

G <- withr::with_seed(1, paste(sample(c("A", "C", "G", "T"), 60, TRUE), collapse = ""))
rc <- function(s) as.character(Biostrings::reverseComplement(Biostrings::DNAString(s)))

xb <- function(a, b, a_start, a_end, b_start, b_end, strand, cs, len_a, len_b,
               matches = a_end - a_start + 1) {
  ka <- as.integer(strsplit(a, ".", fixed = TRUE)[[1]])
  kb <- as.integer(strsplit(b, ".", fixed = TRUE)[[1]])
  data.frame(path_a = ka[1], scaffold_a = ka[2], path_b = kb[1], scaffold_b = kb[2], block = 1L,
             len_a = len_a, len_b = len_b, a_start = a_start, a_end = a_end, b_start = b_start,
             b_end = b_end, strand = strand, matches = matches, cs = cs)
}

pieces <- function(...) {
  x <- list(...)
  k <- vapply(x, `[[`, "", 1)
  data.frame(key = k, method = vapply(x, `[[`, "", 2),
             path = as.integer(sub("\\..*", "", k)), scaffold = as.integer(sub(".*\\.", "", k)),
             sequence = vapply(x, `[[`, "", 3), circular = vapply(x, `[[`, TRUE, 4))
}

keeps_seq <- function(l, p) {
  all(vapply(seq_len(nrow(p)), function(i) {
    s <- toupper(p$sequence[i])
    r <- l$rows[i, ]
    st <- r$start
    if (r$dir == -1L) {
      s <- rc(s)
      st <- nchar(s) + 1L - st
    }
    rot <- paste0(substring(s, st), substr(s, 1, st - 1))
    nchar(r$aligned) == l$ncol && identical(gsub("-", "", r$aligned), rot) &&
      (p$circular[i] || st == 1L)
  }, TRUE))
}

B40 <- paste0(substr(G, 1, 20), substr(G, 41, 60))
A61 <- withr::with_seed(2, sample(c("A", "C", "G", "T"), 61, TRUE))
A61[11] <- "A"
A61[32:34] <- c("A", "C", "G")
A61 <- paste(A61, collapse = "")
B58 <- paste0(substr(A61, 1, 10), "G", substr(A61, 12, 31), substr(A61, 35, 61))
T50 <- substr(G, 1, 50)
Q55 <- paste0(T50, substr(T50, 1, 5))
S600 <- withr::with_seed(3, paste(sample(c("A", "C", "G", "T"), 600, TRUE), collapse = ""))
G5 <- G
substr(G5, 5, 5) <- "N"
C30 <- G5
substr(C30, 30, 30) <- "N"
T57 <- withr::with_seed(4, sample(c("A", "C", "G", "T"), 57, TRUE))
T57[11] <- "A"
T57 <- paste(T57, collapse = "")
Q60 <- rc(paste0(substr(T57, 1, 10), "C", substr(T57, 12, 31), "TTG", substr(T57, 32, 57)))
G31 <- paste0(substr(G, 31, 60), substr(G, 1, 30))
H60 <- withr::with_seed(7, sample(c("C", "G", "T"), 60, TRUE))
H60[21:24] <- "A"
H60 <- paste(H60, collapse = "")
X65 <- paste0(substr(H60, 1, 20), "AAAAA", substr(H60, 21, 60))
stretch_b <- xb("101.1", "301.1", 1, 60, 1, 40, "+", paste0(":20+", tolower(substr(G, 21, 40)), ":20"), 60, 40)

cases <- list(
  rot = list(
    p = pieces(list("101.1", "A", G, TRUE),
               list("301.1", "B", paste0(substr(G, 21, 60), substr(G, 1, 20)), TRUE)),
    b = xb("101.1", "301.1", 1, 60, 41, 100, "+", ":60", 60, 60)
  ),
  rev = list(
    p = pieces(list("101.1", "A", G, TRUE), list("301.1", "B", rc(G), TRUE)),
    b = xb("101.1", "301.1", 1, 60, 1, 60, "-", ":60", 60, 60)
  ),
  snp = list(
    p = pieces(list("301.1", "A", A61, TRUE), list("101.1", "B", B58, TRUE)),
    b = xb("101.1", "301.1", 1, 58, 1, 61, "+", ":10*ag:20-acg:27", 58, 61)
  ),
  stretch = list(
    p = pieces(list("301.1", "B", B40, TRUE), list("101.1", "A", G, TRUE)),
    b = stretch_b
  ),
  two = list(
    p = pieces(list("101.1", "A", G, TRUE), list("301.1", "B", substr(G, 1, 35), FALSE),
               list("301.2", "B", substr(G, 36, 60), FALSE)),
    b = rbind(xb("101.1", "301.1", 1, 35, 1, 35, "+", ":35", 60, 35),
              xb("101.1", "301.2", 36, 60, 1, 25, "+", ":25", 60, 25))
  ),
  wrap = list(
    p = pieces(list("101.1", "A", G, TRUE),
               list("301.1", "B", paste0(substr(G, 41, 60), substr(G, 1, 20)), FALSE),
               list("301.2", "B", substr(G, 21, 40), FALSE)),
    b = rbind(xb("101.1", "301.1", 41, 60, 1, 20, "+", ":20", 60, 40),
              xb("101.1", "301.1", 1, 20, 21, 40, "+", ":20", 60, 40),
              xb("101.1", "301.2", 21, 40, 1, 20, "+", ":20", 60, 20))
  ),
  minus = list(
    p = pieces(list("101.1", "Q", Q60, TRUE), list("301.1", "T", T57, TRUE)),
    b = xb("101.1", "301.1", 1, 60, 1, 57, "-", ":10*ac:20+ttg:26", 60, 57)
  ),
  nofree = list(
    p = pieces(list("101.1", "A", G, FALSE), list("301.1", "B", G31, FALSE)),
    b = rbind(xb("101.1", "301.1", 31, 60, 1, 30, "+", ":30", 60, 60),
              xb("101.1", "301.1", 1, 30, 31, 60, "+", ":30", 60, 60))
  ),
  fan = list(
    p = pieces(list("101.1", "A", G, TRUE),
               list("201.1", "F", paste0(substr(G, 31, 40), substr(G, 1, 40)), FALSE),
               list("301.1", "Z", substr(G, 1, 40), TRUE)),
    b = rbind(xb("101.1", "201.1", 1, 40, 11, 50, "+", ":40", 60, 50),
              xb("101.1", "301.1", 1, 40, 1, 40, "+", ":40", 60, 40),
              xb("201.1", "301.1", 1, 50, 31, 80, "+", ":50", 50, 40))
  ),
  twin = list(
    p = pieces(list("301.1", "Z", substr(G, 1, 50), TRUE),
               list("101.1", "A", paste0(substr(G, 1, 50), substr(G, 1, 10)), TRUE),
               list("102.1", "A2", paste0(substr(G, 1, 50), substr(G, 1, 10)), TRUE)),
    b = rbind(xb("101.1", "301.1", 1, 60, 1, 60, "+", ":60", 60, 50),
              xb("101.1", "102.1", 1, 60, 1, 60, "+", ":60", 60, 60),
              xb("102.1", "301.1", 1, 60, 1, 60, "+", ":60", 60, 50, matches = 55))
  ),
  poly = list(
    p = pieces(list("101.1", "G", H60, TRUE), list("201.1", "X", X65, TRUE),
               list("301.1", "Z", X65, TRUE)),
    b = rbind(xb("101.1", "201.1", 1, 60, 1, 65, "+", ":20-aaaaa:40", 60, 65),
              xb("101.1", "301.1", 1, 60, 1, 65, "+", ":24-aaaaa:36", 60, 65),
              xb("201.1", "301.1", 1, 65, 1, 65, "+", ":65", 65, 65))
  ),
  endin = list(
    p = pieces(list("101.1", "C", substr(G, 1, 50), TRUE),
               list("201.1", "O", paste0(substr(G, 1, 50), substr(G, 1, 10)), FALSE),
               list("301.1", "L", paste0(substr(G, 31, 50), substr(G, 1, 10)), FALSE)),
    b = rbind(xb("201.1", "101.1", 1, 60, 1, 60, "+", ":60", 60, 50, matches = 50),
              xb("301.1", "101.1", 1, 30, 31, 60, "+", ":30", 30, 50),
              xb("301.1", "201.1", 1, 30, 31, 60, "+", ":30", 30, 60))
  ),
  via = list(
    p = pieces(list("301.1", "B", B40, TRUE), list("101.1", "A", G, TRUE),
               list("401.1", "C", substr(G, 21, 40), FALSE)),
    b = rbind(stretch_b, xb("101.1", "401.1", 21, 40, 1, 20, "+", ":20", 60, 20))
  ),
  nomatch = list(
    p = pieces(list("301.1", "B", B40, TRUE), list("101.1", "A", G, TRUE),
               list("401.1", "C", "ACGTTGCAACGTAGC", FALSE)),
    b = stretch_b
  ),
  long = list(
    p = pieces(list("301.1", "T", T50, TRUE), list("101.1", "Q", Q55, FALSE)),
    b = xb("101.1", "301.1", 1, 55, 1, 55, "+", ":55", 55, 50)
  ),
  case = list(
    p = pieces(list("101.1", "A", G5, TRUE), list("301.1", "B", tolower(G5), TRUE),
               list("401.1", "C", C30, TRUE)),
    b = rbind(xb("101.1", "301.1", 1, 60, 1, 60, "+", ":60", 60, 60),
              xb("101.1", "401.1", 1, 60, 1, 60, "+", ":60", 60, 60))
  ),
  ribbon = list(
    p = pieces(list("301.1", "B", S600, FALSE), list("101.1", "A", S600, FALSE)),
    b = rbind(xb("101.1", "301.1", 1, 300, 1, 300, "+", ":300", 600, 600),
              xb("101.1", "301.1", 301, 600, 301, 600, "-", ":300", 600, 600, matches = 290),
              xb("101.1", "301.1", 1, 199, 402, 600, "+", ":199", 600, 600))
  )
)
lay <- function(cs, guide = 1L) auto_cross_layout(cs$b, cs$p, guide)

test_that("same circle with a different start lines up with no differences", {
  R <- paste0(substr(G, 21, 60), substr(G, 1, 20))
  p <- pieces(list("101.1", "A", G, TRUE), list("301.1", "B", R, TRUE))
  b <- xb("101.1", "301.1", 1, 60, 41, 100, "+", ":60", 60, 60)
  l <- auto_cross_layout(b, p)
  expect_equal(l$ncol, 60)
  expect_equal(l$rows$aligned[1], l$rows$aligned[2])
  expect_equal(l$rows$start, c(1L, 41L))
  expect_equal(nrow(auto_cross_diffs(l, p)), 0)
})

test_that("reverse strand lines up with no differences", {
  l <- lay(cases$rev)
  expect_equal(l$rows$dir, c(1L, -1L))
  expect_equal(l$rows$aligned[1], l$rows$aligned[2])
  expect_equal(l$rows$aligned[1], G)
  expect_equal(l$rows$start, c(1L, 60L))
  expect_equal(l$rows$via, c(NA, "101.1"))
  expect_equal(nrow(auto_cross_diffs(l, cases$rev$p)), 0)
})

test_that("a base change and a small gap are found", {
  l <- lay(cases$snp)
  expect_equal(l$ncol, 61)
  d <- auto_cross_diffs(l, cases$snp$p)
  expect_equal(d$kind, c("base", "gap"))
  expect_equal(d$size, c(1, 3))
  expect_equal(d$col1, c(11, 32))
  expect_equal(d$col2, c(11, 34))
  expect_equal(d$has[2], "A")
  expect_equal(d$lacks, c("", "B"))
  cls <- attr(d, "cls")
  expect_equal(nchar(cls), 61)
  expect_equal(substr(cls, 11, 11), "1")
  expect_equal(substr(cls, 32, 34), "222")
  expect_equal(gsub("[12]", "", cls), strrep("0", 57))
})

test_that("a minus-strand block with edits gives one base change and one small gap", {
  for (g in 1:2) {
    d <- auto_cross_diffs(lay(cases$minus, g), cases$minus$p)
    expect_equal(sort(d$kind), c("base", "gap"))
    expect_equal(d$size[d$kind == "gap"], 3)
    expect_equal(c(d$has[d$kind == "gap"], d$lacks[d$kind == "gap"]), c("Q", "T"))
  }
})

test_that("a base change is listed inside a stretch another result lacks", {
  B <- G
  substr(B, 30, 30) <- if (substr(G, 30, 30) == "A") "C" else "A"
  p <- pieces(list("101.1", "A", G, TRUE), list("201.1", "B", B, TRUE),
              list("301.1", "C", substr(G, 1, 20), FALSE))
  b <- rbind(xb("101.1", "201.1", 1, 60, 1, 60, "+", ":29*ac:30", 60, 60),
             xb("101.1", "301.1", 1, 20, 1, 20, "+", ":20", 60, 20))
  l <- auto_cross_layout(b, p)
  d <- auto_cross_diffs(l, p)
  expect_equal(d$kind, c("gap", "base"))
  expect_equal(c(d$col1, d$col2), c(21, 30, 60, 30))
  expect_equal(d$has, c("A, B", "A, B"))
  expect_equal(d$lacks, c("C", ""))
  expect_equal(substr(attr(d, "cls"), 29, 31), "212")
  d2 <- auto_cross_diffs(auto_cross_layout(b, p[1:2, ]), p[1:2, ])
  expect_equal(c(d2$kind, d2$col1, d2$lacks), c("base", "30", ""))
  expect_equal(attr(d2, "cls"), paste0(strrep("0", 29), "1", strrep("0", 30)))
})

test_that("two linear pieces of one circle with different starts keep their sequences", {
  for (g in 1:2) {
    expect_no_error(l <- lay(cases$nofree, g))
    expect_true(all(l$rows$placed))
    expect_true(keeps_seq(l, cases$nofree$p))
  }
})

test_that("a stretch only in one result opens columns in the guide and is listed", {
  l <- lay(cases$stretch)
  expect_equal(l$ncol, 60)
  expect_equal(nchar(gsub("-", "", l$rows$aligned[1])), 40)
  expect_equal(substr(l$rows$aligned[1], 21, 40), strrep("-", 20))
  expect_equal(l$rows$aligned[2], G)
  d <- auto_cross_diffs(l, cases$stretch$p, gap_max = 10)
  expect_equal(nrow(d), 1)
  expect_equal(d$kind, "stretch")
  expect_equal(d$size, 20)
  expect_equal(c(d$col1, d$col2), c(21, 40))
  expect_equal(c(d$has, d$lacks), c("A", "B"))
  expect_equal(attr(d, "cls"), paste0(strrep("0", 20), strrep("3", 20), strrep("0", 20)))
  expect_equal(auto_cross_diffs(l, cases$stretch$p)$kind, "gap")
})

test_that("a result in two pieces is judged as one", {
  for (g in 1:2) {
    l <- lay(cases$two, g)
    expect_true(all(l$rows$placed))
    expect_equal(l$ncol, 60)
    expect_equal(nrow(auto_cross_diffs(l, cases$two$p)), 0)
  }
})

test_that("a linear piece across the guide's start is not split", {
  l <- lay(cases$wrap)
  expect_true(all(l$rows$placed))
  expect_equal(l$ncol, 60)
  expect_equal(l$rows$start[2:3], c(1L, 1L))
  expect_equal(nrow(auto_cross_diffs(l, cases$wrap$p)), 0)
})

test_that("a circle wrapping past its end on its via lines up with the guide where they match", {
  l <- lay(cases$fan)
  expect_equal(l$rows$via, c(NA, "101.1", "201.1"))
  expect_equal(substr(l$rows$aligned[3], 11, 50), substr(G, 1, 40))
  expect_equal(l$rows$start[3], 1L)
  d <- auto_cross_diffs(l, cases$fan$p)
  expect_equal(d$col1, c(1, 51))
  expect_equal(d$has, c("F", "A"))
  expect_equal(d$lacks, c("A, Z", "F, Z"))
})

test_that("two identical results line up base for base when both overrun a shorter circle", {
  l <- lay(cases$twin)
  expect_equal(l$rows$aligned[2], l$rows$aligned[3])
  d <- auto_cross_diffs(l, cases$twin$p)
  expect_equal(nrow(d), 1)
  expect_equal(c(d$kind, d$size, d$has, d$lacks), c("gap", "10", "A, A2", "Z"))
})

test_that("an indel placed differently by two partners follows the via", {
  l <- lay(cases$poly)
  expect_equal(l$rows$via, c(NA, "101.1", "201.1"))
  expect_equal(l$rows$aligned[2], l$rows$aligned[3])
  d <- auto_cross_diffs(l, cases$poly$p)
  expect_equal(nrow(d), 1)
  expect_equal(c(d$kind, d$size, d$has, d$lacks), c("gap", "5", "X, Z", "G"))
})

test_that("a linear piece is lined up through the partner that places all its bases", {
  l <- lay(cases$endin)
  expect_equal(l$rows$via, c(NA, "101.1", "201.1"))
  expect_equal(l$ncol, 60)
  expect_equal(l$rows$aligned[3], paste0(strrep("-", 30), cases$endin$p$sequence[3]))
})

test_that("a piece is placed through another row when it does not match the guide", {
  l <- lay(cases$via)
  expect_equal(l$rows$via, c(NA, "301.1", "101.1"))
  expect_true(l$rows$placed[3])
  expect_equal(l$ncol, 60)
  expect_equal(l$rows$aligned[3], paste0(strrep("-", 20), substr(G, 21, 40), strrep("-", 20)))
  d <- auto_cross_diffs(l, cases$via$p)
  expect_equal(d$has, c("B, A", "A, C", "B, A"))
  expect_equal(d$lacks, c("C", "B", "C"))
})

test_that("contigs unrelated to the guide still line up with each other", {
  x <- "ACGTTGCAACGTAGCTTAGGCATCGA"
  y <- "GGATCCTTAACCGGTTAAGGCCTTAAGG"
  p <- pieces(list("101.1", "A", x, FALSE), list("101.2", "A", y, FALSE),
              list("201.1", "B", x, FALSE), list("201.2", "B", y, FALSE))
  b <- rbind(xb("101.1", "201.1", 1, nchar(x), 1, nchar(x), "+", paste0(":", nchar(x)), nchar(x), nchar(x)),
             xb("101.2", "201.2", 1, nchar(y), 1, nchar(y), "+", paste0(":", nchar(y)), nchar(y), nchar(y)))
  l <- auto_cross_layout(b, p)
  expect_equal(l$ncol, nchar(x) + nchar(y))
  expect_equal(l$rows$aligned[2], l$rows$aligned[4])
  expect_equal(nrow(auto_cross_diffs(l, p)), 0L)
})

test_that("a piece matching nothing is appended as not lined up", {
  l <- lay(cases$nomatch)
  expect_equal(l$rows$placed, c(TRUE, TRUE, FALSE))
  expect_true(is.na(l$rows$via[3]))
  expect_equal(l$ncol, 60 + 15)
  expect_equal(l$rows$aligned[3], paste0(strrep("-", 60), "ACGTTGCAACGTAGC"))
  expect_no_error(auto_cross_diffs(l, cases$nomatch$p))
})

test_that("a block longer than a circular target places each base once", {
  for (g in 1:2) {
    l <- lay(cases$long, g)
    expect_equal(l$ncol, 55)
    expect_true(all(l$rows$placed))
    expect_true(keeps_seq(l, cases$long$p))
  }
  d <- auto_cross_diffs(lay(cases$long), cases$long$p)
  expect_equal(c(d$kind, d$size, d$has, d$lacks), c("gap", "5", "Q", "T"))
})

test_that("lower case and N do not create differences; N against a base does", {
  p <- cases$case$p
  l <- auto_cross_layout(cases$case$b, p[1:2, ])
  expect_equal(l$rows$aligned[2], G5)
  expect_equal(nrow(auto_cross_diffs(l, p[1:2, ])), 0)
  d <- auto_cross_diffs(lay(cases$case), p)
  expect_equal(c(d$kind, d$col1, d$size), c("base", "30", "1"))
})

test_that("blocks left off the main line become ribbons only at ribbon_min or longer", {
  l <- lay(cases$ribbon)
  expect_equal(l$ncol, 900)
  expect_equal(l$ribbons,
               data.frame(key_a = "101.1", col1_a = 301L, col2_a = 600L,
                          key_b = "301.1", col1_b = 900L, col2_b = 601L))
  expect_equal(names(lay(cases$rot)$ribbons), names(l$ribbons))
  expect_equal(nrow(lay(cases$rot)$ribbons), 0)
})

test_that("auto_cross_blocks drops rows for a missing piece or a changed length", {
  con <- DBI::dbConnect(RSQLite::SQLite(), auto_test_db(withr::local_tempdir()))
  on.exit(DBI::dbDisconnect(con))
  DBI::dbAppendTable(con, "assemblies", data.frame(
    ID = "S1", path = 1:2, scaffold = 1L, topology = "circular", ignore = 0L,
    sequence = c("ACGTACGTAC", "ACGTACGTACGT")
  ))
  DBI::dbExecute(con, "INSERT INTO auto_cross VALUES
    ('S1', 1, 1, 2, 1, 1, 10, 12, 1, 10, 1, 10, '+', 10, ':10', NULL),
    ('S1', 1, 1, 2, 1, 2, 10, 13, 1, 10, 1, 10, '+', 10, ':10', NULL),
    ('S1', 1, 1, 3, 1, 1, 10, 12, 1, 10, 1, 10, '+', 10, ':10', NULL),
    ('S2', 1, 1, 2, 1, 1, 10, 12, 1, 10, 1, 10, '+', 10, ':10', NULL)")
  x <- auto_cross_blocks(con, "S1")
  expect_equal(nrow(x), 1)
  expect_equal(c(x$path_b, x$block, x$len_b), c(2, 1, 12))
  expect_true(all(auto_cross_cols %in% names(x)))
  DBI::dbExecute(con, "DROP TABLE auto_cross")
  y <- auto_cross_blocks(con, "S1")
  expect_equal(nrow(y), 0)
  expect_true(all(auto_cross_cols %in% names(y)))
})

test_that("every layout row keeps its sequence (invariant)", {
  for (nm in names(cases)) {
    for (g in seq_len(nrow(cases[[nm]]$p))) {
      expect_true(keeps_seq(lay(cases[[nm]], g), cases[[nm]]$p), label = paste(nm, g))
    }
  }
})

notes_db <- function(seqB, ignoreB = 0L, blocks = TRUE) {
  d <- withr::local_tempdir(.local_envir = parent.frame())
  con <- DBI::dbConnect(RSQLite::SQLite(), auto_test_db(d))
  withr::defer(DBI::dbDisconnect(con), envir = parent.frame())
  DBI::dbAppendTable(con, "assemblies", data.frame(
    ID = "S1", path = c(101L, 201L, if (length(seqB) > 1) 201L), scaffold = c(1L, 1L, if (length(seqB) > 1) 2L),
    topology = "circular", ignore = c(0L, 0L, if (length(seqB) > 1) ignoreB),
    sequence = c(G, seqB)))
  if (blocks) {
    DBI::dbExecute(con, "INSERT INTO auto_cross VALUES
      ('S1', 101, 1, 201, 1, 1, 60, ?, 1, 60, 1, ?, '+', 40, ?, NULL)",
      params = list(nchar(seqB[1]), nchar(seqB[1]), ":60"))
  }
  con
}
note_s <- function(status = c("ok", "ok")) {
  data.frame(set = c("A", "B"), assembler = c("GetOrganelle", "MitoFinder"), status = status,
             path = c(101L, 201L), stringsAsFactors = FALSE)
}

test_that("notes say same, base changes and small gaps", {
  con <- notes_db(G)
  DBI::dbExecute(con, "UPDATE auto_cross SET cs = ':60'")
  expect_equal(auto_cross_notes(con, "S1", note_s()),
               c("MitoFinder-B: same", "GetOrganelle-A: same"))
  S <- G
  substr(S, 11, 11) <- if (substr(G, 11, 11) == "A") "C" else "A"
  S <- paste0(substr(S, 1, 40), substr(S, 44, 60))
  con <- notes_db(S)
  DBI::dbExecute(con, "UPDATE auto_cross SET len_b = 57, b_end = 57, cs = ?",
                 params = list(paste0(":10*", tolower(substr(S, 11, 11)), tolower(substr(G, 11, 11)),
                                      ":29+", tolower(substr(G, 41, 43)), ":17")))
  expect_equal(auto_cross_notes(con, "S1", note_s()),
               c("MitoFinder-B: 1 base pair, 1 small gap", "GetOrganelle-A: 1 base pair, 1 small gap"))
})

test_that("a stretch is extra on one row and missing on the other", {
  long <- paste0(G, withr::with_seed(5, paste(sample(c("A", "C", "G", "T"), 60, TRUE), collapse = "")))
  con <- notes_db(G)
  DBI::dbExecute(con, "UPDATE assemblies SET sequence = ?, topology = 'linear' WHERE path = 101",
                 params = list(long))
  DBI::dbExecute(con, "UPDATE assemblies SET topology = 'linear'")
  DBI::dbExecute(con, "UPDATE auto_cross SET len_a = 120, a_end = 60, cs = ':60'")
  expect_equal(auto_cross_notes(con, "S1", note_s()),
               c("MitoFinder-B: 60 bp extra", "GetOrganelle-A: 60 bp missing"))
})

test_that("failed rows, missing blocks and ignored pieces give NA or are left out", {
  con <- notes_db(G)
  DBI::dbExecute(con, "UPDATE auto_cross SET cs = ':60'")
  n <- auto_cross_notes(con, "S1", note_s(c("ok", "failed")))
  expect_true(is.na(n[2]))
  expect_true(is.na(n[1]))
  con2 <- notes_db(G, blocks = FALSE)
  expect_true(all(is.na(auto_cross_notes(con2, "S1", note_s()))))
  con3 <- notes_db(c(G, "ACGTACGT"), ignoreB = 1L)
  DBI::dbExecute(con3, "UPDATE auto_cross SET cs = ':60'")
  s <- note_s()
  expect_equal(auto_cross_notes(con3, "S1", s)[1], "MitoFinder-B: same")
})

cross_sets <- function(con) {
  auto_add_set(con, "A", "GetOrganelle")
  auto_add_set(con, "B", "MitoFinder")
}
shown_df <- function(set, path, scaffold) {
  data.frame(set = set, path = as.integer(path), scaffold = as.integer(scaffold), stringsAsFactors = FALSE)
}
S_SNP <- G
substr(S_SNP, 11, 11) <- if (substr(G, 11, 11) == "A") "C" else "A"
S_SNP <- paste0(substr(S_SNP, 1, 40), substr(S_SNP, 44, 60))
snp_gap_prep <- function(con) {
  DBI::dbExecute(con, "UPDATE auto_cross SET len_b = 57, b_end = 57, cs = ?",
                 params = list(paste0(":10*", tolower(substr(S_SNP, 11, 11)), tolower(substr(G, 11, 11)),
                                      ":29+", tolower(substr(G, 41, 43)), ":17")))
  cross_sets(con)
}

test_that("the viewer payload has one labelled row per shown piece", {
  con <- notes_db(c(G, "ACGTACGT"), ignoreB = 1L)
  cross_sets(con)
  DBI::dbExecute(con, "UPDATE auto_cross SET cs = ':60'")
  DBI::dbExecute(con, "INSERT INTO assemblies (ID, path, scaffold, topology, ignore, sequence)
                       VALUES ('S1', 102, 1, 'circular', 0, ?)", params = list(G))
  DBI::dbExecute(con, "INSERT INTO auto_checks (ID, path, scaffold, repeat_blocks) VALUES ('S1', 101, 1, '5-10;55-65')")
  p <- auto_cross_payload(con, "S1", shown_df(c("A", "B", "B"), c(101, 201, 201), c(1, 1, 2)), version = 3L)
  expect_equal(vapply(p$rows, `[[`, "", "label"),
               c("GetOrganelle-A path 101", "MitoFinder-B contig 1", "MitoFinder-B contig 2 (ignored)"))
  expect_equal(vapply(p$rows, `[[`, "", "key"), c("101.1", "201.1", "201.2"))
  expect_equal(vapply(p$rows, `[[`, 1L, "method"), c(0L, 1L, 1L))
  expect_equal(vapply(p$rows, `[[`, 1L, "length"), c(60L, 60L, 8L))
  expect_equal(p$rows[[1]]$repeats, list(c(5L, 10L, 1L, 0L), c(55L, 65L, 2L, 0L)))
  expect_equal(p$rows[[2]]$repeats, list())
  expect_false(p$rows[[3]]$placed)
  expect_equal(nchar(p$cls), p$ncol)
  expect_equal(p$guide, "101.1")
  expect_equal(p$version, 3L)
  expect_equal(auto_cross_payload(con, "S1", shown_df(c("A", "B"), c(101, 201), c(1, 1)), guide = "201.1")$guide,
               "201.1")
  expect_equal(auto_cross_payload(con, "S1", shown_df(c("A", "B"), c(101, 201), c(1, 1)), guide = "201.2")$guide,
               "101.1")
})

test_that("differences use shown names and positions follow the guide row", {
  con <- notes_db(S_SNP)
  snp_gap_prep(con)
  p <- auto_cross_payload(con, "S1", shown_df(c("A", "B"), c(101, 201), c(1, 1)))
  expect_equal(p$diffs$kind, c("base", "gap"))
  expect_equal(p$diffs$has, c(paste0("GetOrganelle-A: ", substr(G, 11, 11), "; MitoFinder-B: ", substr(S_SNP, 11, 11)),
                              "GetOrganelle-A"))
  expect_equal(p$diffs$lacks, c("", "MitoFinder-B"))
  d <- auto_cross_diff_rows(p)
  expect_equal(d$kind, c("Base pair", "Small gap"))
  expect_equal(d$size, c("1 bp", "3 bp"))
  expect_equal(d$pos, c("11", "41-43"))
  p2 <- auto_cross_payload(con, "S1", shown_df(c("A", "B"), c(101, 201), c(1, 1)), guide = "201.1")
  expect_equal(auto_cross_diff_rows(p2)$pos, c("11", "GetOrganelle-A: 41-43"))
})

test_that("one shown result gives no differences and no shown piece gives empty rows", {
  con <- notes_db(S_SNP)
  snp_gap_prep(con)
  p <- auto_cross_payload(con, "S1", shown_df("A", 101, 1))
  expect_length(p$rows, 1L)
  expect_equal(nrow(p$diffs), 0L)
  expect_equal(nrow(auto_cross_diff_rows(p)), 0L)
  j <- as.character(jsonlite::toJSON(p[c("rows", "ribbons")], auto_unbox = TRUE))
  expect_match(j, '^\\{"rows":\\[\\{')
  expect_match(j, '"repeats":\\[\\]')
  expect_match(j, '"ribbons":\\[\\]')
  e <- auto_cross_payload(con, "S1", shown_df(character(0), integer(0), integer(0)))
  expect_length(e$rows, 0L)
  expect_equal(e$ncol, 0L)
  expect_equal(nrow(e$diffs), 0L)
  expect_match(as.character(jsonlite::toJSON(e[c("rows", "ribbons")], auto_unbox = TRUE)), '"rows":\\[\\]')
})

test_that("no saved rows gives no payload", {
  con <- notes_db(G, blocks = FALSE)
  expect_null(auto_cross_payload(con, "S1", shown_df(c("A", "B"), c(101, 201), c(1, 1))))
})

test_that("the compare section follows its switches, path, pieces and guide", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "INSERT INTO auto_cross VALUES ('S2', 101, 1, 201, 1, 1, 4, 4, 1, 4, 1, 4, '+', 4, ':4', NULL)")
  testthat::local_mocked_bindings(showModal = function(ui, ...) invisible())
  ms <- shiny::MockShinySession$new()
  ms$userData$con <- f$con
  ms$userData$dir_out <- f$out
  sent <- list()
  ms$sendCustomMessage <- function(type, message) sent[[length(sent) + 1L]] <<- list(type = type, msg = message)
  suppressWarnings(shiny::testServer(assemble_server, args = list(id = "a"), session = ms, {
    session$flushReact()
    session$setInputs(compare_pick = which(filtered_data()$ID == "S2"))
    cmp <- environment(auto_compare_open)
    k <- function() paste(cmp$auto_x_shown()$path, cmp$auto_x_shown()$scaffold, sep = ".")
    expect_equal(k(), c("101.1", "201.1", "201.2"))
    html <- as.character(output$auto_cross$html)
    expect_match(html, "Compare results with each other")
    expect_match(html, "a-auto_x_path_1")
    expect_match(html, "a-auto_x_pieces_2")
    expect_no_match(html, "a-auto_x_show_3")
    p <- cmp$auto_x_pay()
    expect_equal(p$guide, "101.1")
    v <- p$version
    session$setInputs(auto_x_pieces_2 = "2")
    expect_equal(k(), c("101.1", "201.2"))
    expect_equal(cmp$auto_x_pay()$guide, "101.1")
    expect_gt(cmp$auto_x_pay()$version, v)
    session$setInputs(auto_x_pieces_2 = NULL)
    expect_equal(k(), "101.1")
    session$setInputs(auto_x_path_1 = "102")
    expect_equal(k(), "102.1")
    session$setInputs(auto_x_show_1 = FALSE)
    expect_equal(nrow(cmp$auto_x_shown()), 0L)
    expect_match(as.character(output$auto_x_note$html), "Switch on at least one result.")
    session$setInputs(auto_x_show_1 = TRUE, auto_x_pieces_2 = c("1", "2"), auto_x_path_1 = "101")
    session$setInputs(auto_x_diff = 1)
  }))
  types <- vapply(sent, `[[`, "", "type")
  m <- sent[types == "mpcross"]
  expect_gt(length(m), 0L)
  last <- m[[length(m)]]$msg
  expect_equal(last$id, "a-auto_cross_canvas")
  expect_null(last$guideInput)
  expect_null(last$diffs)
})

test_that("a base change row names each result's bases, groups agreeing results and shortens long runs", {
  con <- notes_db(S_SNP)
  snp_gap_prep(con)
  auto_add_set(con, "C", "MitoZ", mitoz_clade = "Chordata")
  DBI::dbExecute(con, "INSERT INTO assemblies (ID, path, scaffold, topology, ignore, sequence)
                       VALUES ('S1', 301, 1, 'circular', 0, ?)", params = list(G))
  DBI::dbExecute(con, "INSERT INTO auto_cross VALUES ('S1', 101, 1, 301, 1, 1, 60, 60, 1, 60, 1, 60, '+', 60, ':60', NULL)")
  p <- auto_cross_payload(con, "S1", shown_df(c("A", "B", "C"), c(101, 201, 301), c(1, 1, 1)))
  expect_equal(p$diffs$has[p$diffs$kind == "base"],
               paste0("GetOrganelle-A, MitoZ-C: ", substr(G, 11, 11), "; MitoFinder-B: ", substr(S_SNP, 11, 11)))
  expect_equal(p$diffs$lacks[p$diffs$kind == "gap"], "MitoFinder-B")
  S11 <- G
  substr(S11, 11, 21) <- chartr("ACGT", "TGCA", substr(G, 11, 21))
  con2 <- notes_db(S11)
  cross_sets(con2)
  sub_ops <- paste0("*", tolower(strsplit(substr(S11, 11, 21), "")[[1]]), tolower(strsplit(substr(G, 11, 21), "")[[1]]),
                    collapse = "")
  DBI::dbExecute(con2, "UPDATE auto_cross SET cs = ?", params = list(paste0(":10", sub_ops, ":39")))
  d <- auto_cross_payload(con2, "S1", shown_df(c("A", "B"), c(101, 201), c(1, 1)))$diffs
  expect_equal(d$size, 11L)
  expect_equal(d$has, paste0("GetOrganelle-A: ", substr(G, 11, 20), "...; MitoFinder-B: ", substr(S11, 11, 20), "..."))
})

test_that("piece switches exist when another path of the result has several pieces", {
  f <- auto_pick_db(withr::local_tempdir())
  on.exit(DBI::dbDisconnect(f$con))
  DBI::dbExecute(f$con, "INSERT INTO auto_cross VALUES ('S2', 101, 1, 201, 1, 1, 4, 4, 1, 4, 1, 4, '+', 4, ':4', NULL)")
  DBI::dbAppendTable(f$con, "assemblies", data.frame(ID = "S2", path = 102L, scaffold = 2L, topology = "linear",
                                                     length = 4L, ignore = 1L, depth = "5 5", sequence = "ACGT"))
  testthat::local_mocked_bindings(showModal = function(ui, ...) invisible())
  ms <- shiny::MockShinySession$new()
  ms$userData$con <- f$con
  ms$userData$dir_out <- f$out
  upd <- list()
  ms$sendInputMessage <- function(inputId, message) upd[[inputId]] <<- message
  suppressWarnings(shiny::testServer(assemble_server, args = list(id = "a"), session = ms, {
    session$flushReact()
    session$setInputs(compare_pick = which(filtered_data()$ID == "S2"))
    cmp <- environment(auto_compare_open)
    expect_equal(rv$auto_cmp$set[1], "default")
    expect_equal(rv$auto_cmp$path[1], 101L)
    expect_match(as.character(output$auto_cross$html), "a-auto_x_pieces_1")
    k <- function() paste(cmp$auto_x_shown()$path, cmp$auto_x_shown()$scaffold, sep = ".")
    session$setInputs(auto_x_path_1 = "101")
    session$setInputs(auto_x_path_1 = "102")
    expect_equal(k()[1], "102.1")
    expect_false("102.2" %in% k())
  }))
  m <- upd[[grep("auto_x_pieces_1$", names(upd), value = TRUE)[1]]]
  expect_false(is.null(m))
  expect_match(as.character(m$options), 'value="1"')
  expect_match(as.character(m$options), 'value="2"')
  expect_equal(as.character(m$value), "1")
})

test_that("repeat blocks that are copies of each other share a family, either strand", {
  x <- "ACGTTGCAAGGCTTAACCGGTTAAGGCCTT"
  y <- "GATTACAGATTACCAGGATCCGATCGGATA"
  rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
  s <- paste0(x, strrep("A", 10), y, strrep("C", 10), rc)
  expect_equal(auto_repeat_families(s, FALSE, c(1L, 41L, 81L), c(30L, 70L, 110L)), c(1L, 2L, 1L))
})

test_that("a tandem repeat block reports its unit length", {
  u <- "TACCAGACATAACATTACAAAACTTAGATTATAAC"
  expect_equal(auto_repeat_period(paste0(u, u, substr(u, 1, 15))), nchar(u))
  expect_equal(auto_repeat_period("ACGTTGCAAGGCTTAACCGGTTAAGGCCTTGATTACA"), 0L)
})
