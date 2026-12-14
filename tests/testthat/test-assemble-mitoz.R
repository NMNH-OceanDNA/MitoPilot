fake_mitoz <- function(dir, assemble_ok = TRUE, slow_ok = FALSE,
                       fa = ">k39_4 topology=circular\nACGTACGT\n") {
  bin <- file.path(dir, "bin")
  dir.create(bin, recursive = TRUE, showWarnings = FALSE)
  calls <- file.path(dir, "calls.txt")
  writeLines(fa, file.path(dir, "canned.fa"), sep = "")
  script <- c(
    "#!/bin/sh",
    paste0("calls='", calls, "'"),
    paste0("canned='", file.path(dir, "canned.fa"), "'"),
    "printf '%s\\n' \"$@\" >> \"$calls\"",
    "echo \"PWD=$(pwd)\" >> \"$calls\"",
    "echo \"PATH=$PATH\" >> \"$calls\"",
    "[ -f \"$HOME/.etetoolkit/taxa.sqlite\" ] && echo ETE_OK >> \"$calls\"",
    "echo '---' >> \"$calls\"",
    "echo 'fake mitoz output'",
    "echo log > mitoz.log",
    "sub=$1",
    "while [ $# -gt 0 ]; do",
    "  case $1 in --workdir) wd=$2;; --outprefix) op=$2;; esac",
    "  shift",
    "done",
    "if [ \"$sub\" = assemble ]; then",
    "  mkdir -p \"$wd/megahit/megahit_out\"",
    "  printf '>k39_4 abun=148.0\\nACGT\\n' > \"$wd/megahit/megahit_out/final.contigs.fa.reformatted.fa\"",
    if (assemble_ok) c(
      "  mkdir -p \"$wd/$op.megahit.result\"",
      "  cp \"$canned\" \"$wd/$op.megahit.result/$op.megahit.mitogenome.fa\"",
      "  exit 0"
    ),
    "  exit 1",
    "fi",
    if (slow_ok) c(
      "mkdir -p \"$wd/$op.result\"",
      "cp \"$canned\" \"$wd/$op.result/$op.mitogenome.fa\"",
      "exit 0"
    ),
    "exit 1"
  )
  writeLines(script, file.path(bin, "mitoz"))
  Sys.chmod(file.path(bin, "mitoz"), "0755")
  list(bin = bin, calls = calls)
}

fake_ete <- function(dir) {
  ete <- file.path(dir, "ete")
  dir.create(ete, showWarnings = FALSE)
  file.create(file.path(ete, "taxa.sqlite"))
  ete
}

fake_reads <- function(dir, lens = c(150L, 151L, 120L)) {
  fq <- file.path(dir, "R1.fastq.gz")
  con <- gzfile(fq, "w")
  writeLines(as.vector(rbind(
    paste0("@r", seq_along(lens)),
    strrep("A", lens), "+", strrep("I", lens)
  )), con)
  close(con)
  fq
}

run_fake <- function(d, f, ..., extra = .mitoz_default, clade = "Chordata",
                     genetic_code = 2L, fq2 = NULL) {
  withr::local_options(MitoPilot.mitoz_bin = f$bin)
  fq <- fake_reads(d)
  if (is.null(fq2)) {
    fq2 <- file.path(d, "R2.fastq.gz")
    file.copy(fq, fq2)
  }
  mitoz_assemble("S1", fq, fq2, file.path(d, "out"), clade, genetic_code,
                 cpus = 4, memory = 24, extra = extra,
                 ete_dir = fake_ete(d), ...)
}

calls <- function(f) if (file.exists(f$calls)) readLines(f$calls) else character()

test_that("mitoz_args builds defaults from the clade", {
  a <- mitoz_args("Annelida-segmented-worms", 5L, 6, 24, 150L, "--assembler megahit")
  val <- function(flag) a[which(a == flag) + 1]
  expect_equal(val("--clade"), "Annelida-segmented-worms")
  expect_equal(val("--requiring_taxa"), "Annelida")
  expect_equal(val("--genetic_code"), "5")
  expect_equal(val("--thread_number"), "6")
  expect_equal(val("--memory"), "2")
  expect_equal(val("--fastq_read_length"), "150")
  expect_equal(val("--assembler"), "megahit")
})

test_that("mitoz_args converts memory GB to whole 10 GB units, rounded down, minimum 1", {
  val <- function(gb) {
    a <- mitoz_args("Chordata", 2L, 1, gb, 150L, "")
    a[which(a == "--memory") + 1]
  }
  expect_equal(val(4), "1")
  expect_equal(val(10), "1")
  expect_equal(val(11), "1")
  expect_equal(val(20), "2")
  expect_equal(val(24), "2")
  expect_equal(val(29), "2")
  expect_equal(val(500), "50")
})

test_that("user --requiring_taxa and --clade in extra win and appear once", {
  a <- mitoz_args("Chordata", 2L, 6, 24, 150L,
                  "--assembler megahit --requiring_taxa Teleostei --clade Mollusca")
  expect_equal(sum(a == "--requiring_taxa"), 1L)
  expect_equal(a[which(a == "--requiring_taxa") + 1], "Teleostei")
  expect_equal(sum(a == "--clade"), 1L)
  expect_equal(a[which(a == "--clade") + 1], "Mollusca")
})

test_that("mitoz_args refuses flags MitoPilot owns and shell characters", {
  for (flag in c("--fq1", "--fq2", "--outprefix", "--workdir")) {
    expect_error(mitoz_args("Chordata", 2L, 6, 24, 150L, paste(flag, "x")),
                 flag, fixed = TRUE)
  }
  expect_error(mitoz_args("Chordata", 2L, 6, 24, 150L, "--workdir=/x"), "--workdir",
               fixed = TRUE)
  expect_error(mitoz_args("Chordata", 2L, 6, 24, 150L, "--assembler megahit; ls"),
               "cannot contain")
})

test_that("format: no file or empty file gives the No-assembly placeholder", {
  d <- withr::local_tempdir()
  mitoz_format_assemblies(file.path(d, "missing.fa"), "ID", d)
  expect_equal(readLines(file.path(d, "ID_assembly_0.fasta")), ">No assembly found")

  d2 <- withr::local_tempdir()
  empty <- file.path(d2, "empty.fa")
  file.create(empty)
  mitoz_format_assemblies(empty, "ID", d2)
  expect_equal(readLines(file.path(d2, "ID_assembly_0.fasta")), ">No assembly found")
  expect_false(file.exists(file.path(d2, "ID_assembly_1.fasta")))
})

test_that("format: one circular record", {
  d <- withr::local_tempdir()
  fa <- file.path(d, "m.fa")
  writeLines(c(">k39_4 topology=circular", "ACGT", "TTGA"), fa)
  mitoz_format_assemblies(fa, "ID", d)
  expect_equal(readLines(file.path(d, "ID_assembly_1.fasta")),
               c(">ID.1.1 circular", "ACGT", "TTGA"))
})

test_that("format: several records keep their own topology, one path", {
  d <- withr::local_tempdir()
  fa <- file.path(d, "m.fa")
  writeLines(c(">k39_4 topology=circular", "ACGT", ">k39_7 topology=linear", "GG"), fa)
  mitoz_format_assemblies(fa, "ID", d)
  expect_equal(list.files(d, "^ID_assembly_"), "ID_assembly_1.fasta")
  expect_equal(readLines(file.path(d, "ID_assembly_1.fasta")),
               c(">ID.1.1 circular", "ACGT", ">ID.1.2 linear", "GG"))
})

test_that("format: header without a topology field is linear", {
  d <- withr::local_tempdir()
  fa <- file.path(d, "m.fa")
  writeLines(c(">k39_4", "ACGT"), fa)
  mitoz_format_assemblies(fa, "ID", d)
  expect_equal(readLines(file.path(d, "ID_assembly_1.fasta")), c(">ID.1.1 linear", "ACGT"))
})

test_that("mitoz_assemble fails clearly on empty clade", {
  d <- withr::local_tempdir()
  f <- fake_mitoz(d)
  for (cl in list(NA_character_, "")) {
    expect_error(run_fake(d, f, clade = cl), "^MitoZ animal group not set$")
  }
  expect_length(calls(f), 0L)
  expect_false(dir.exists(file.path(d, "out")))
})

test_that("mitoz_assemble fails clearly when the env is missing", {
  d <- withr::local_tempdir()
  f <- fake_mitoz(d)
  f$bin <- withr::local_tempdir()
  expect_error(run_fake(d, f), "^MitoZ is not installed in this image/environment$")
  expect_false(dir.exists(file.path(d, "out")))
})

test_that("mitoz_assemble fails clearly when the taxonomy db is missing", {
  d <- withr::local_tempdir()
  f <- fake_mitoz(d)
  withr::local_options(MitoPilot.mitoz_bin = f$bin)
  fq <- fake_reads(d)
  expect_error(
    mitoz_assemble("S1", fq, fq, file.path(d, "out"), "Chordata", 2L, 4, 24,
                   ete_dir = withr::local_tempdir()),
    "^MitoZ is not installed in this image/environment$"
  )
  expect_length(calls(f), 0L)
})

test_that("mitoz_assemble refuses a genetic code MitoZ does not accept", {
  d <- withr::local_tempdir()
  f <- fake_mitoz(d)
  for (gc in c(0L, 7L, 8L, 99L)) {
    expect_error(run_fake(d, f, genetic_code = gc),
                 paste0("^MitoZ does not accept genetic code ", gc, "$"))
  }
  expect_length(calls(f), 0L)
})

test_that("mitoz_assemble refuses bad extra flags before running", {
  d <- withr::local_tempdir()
  f <- fake_mitoz(d)
  expect_error(run_fake(d, f, extra = "--assembler megahit | rm x"), "cannot contain")
  expect_error(run_fake(d, f, extra = "--outprefix other"), "--outprefix", fixed = TRUE)
  expect_length(calls(f), 0L)
})

test_that("mitoz_assemble writes the full output contract", {
  d <- withr::local_tempdir()
  f <- fake_mitoz(d)
  wd <- getwd()
  expect_identical(run_fake(d, f), file.path(d, "out"))
  out <- file.path(d, "out")
  expect_setequal(list.files(out), c("S1_assembly_1.fasta", "S1_summary.txt",
                                     "S1_reads.tar.gz", "assembler.log.txt", "opts.txt"))
  expect_equal(readLines(file.path(out, "S1_assembly_1.fasta")),
               c(">S1.1.1 circular", "ACGTACGT"))
  expect_equal(file.size(file.path(out, "S1_summary.txt")), 0)
  expect_setequal(utils::untar(file.path(out, "S1_reads.tar.gz"), list = TRUE),
                  c("R1.fastq.gz", "R2.fastq.gz"))
  expect_true(any(grepl("fake mitoz output", readLines(file.path(out, "assembler.log.txt")))))
  expect_true(any(grepl("--assembler megahit", readLines(file.path(out, "opts.txt")),
                        fixed = TRUE)))
  a <- calls(f)
  expect_equal(a[1], "assemble")
  expect_true(all(c("--fq1", "--fq2", "--outprefix", "--workdir", "ETE_OK") %in% a))
  work <- a[which(a == "--workdir") + 1]
  expect_equal(dirname(work), normalizePath(d))
  expect_match(basename(work), "^mitoz_work_")
  expect_true(paste0("PWD=", work) %in% a)
  expect_true(paste0("PATH=", f$bin, ":/usr/bin:/bin") %in% a)
  expect_false("findmitoscaf" %in% a)
  expect_identical(getwd(), wd)
  expect_false(file.exists(file.path(wd, "mitoz.log")))
  expect_false(dir.exists(work))
  expect_true(file.exists(file.path(d, "ete", "taxa.sqlite")))
})

test_that("a leftover work dir from an earlier attempt is neither used nor touched", {
  d <- withr::local_tempdir()
  f <- fake_mitoz(d, assemble_ok = FALSE)
  old <- file.path(d, "mitoz_work", "S1.megahit.result", "S1.megahit.mitogenome.fa")
  dir.create(dirname(old), recursive = TRUE)
  writeLines(c(">old topology=circular", "AAAA"), old)
  run_fake(d, f, extra = "--assembler megahit --slow_search")
  expect_equal(readLines(file.path(d, "out", "S1_assembly_0.fasta")), ">No assembly found")
  expect_equal(readLines(old), c(">old topology=circular", "AAAA"))
  expect_length(list.files(d, "^mitoz_work_"), 0L)
})

test_that("a directory the caller owns beside out_dir survives a run", {
  d <- withr::local_tempdir()
  f <- fake_mitoz(d)
  dir.create(file.path(d, "mine"))
  writeLines("keep", file.path(d, "mine", "keep.txt"))
  writeLines("keep", file.path(d, "keep.txt"))
  run_fake(d, f)
  expect_equal(readLines(file.path(d, "mine", "keep.txt")), "keep")
  expect_equal(readLines(file.path(d, "keep.txt")), "keep")
  expect_setequal(list.files(d), c("bin", "calls.txt", "canned.fa", "ete", "keep.txt",
                                   "mine", "out", "R1.fastq.gz", "R2.fastq.gz"))
})

test_that("the reads archive holds both read files by name, links followed", {
  d <- withr::local_tempdir()
  f <- fake_mitoz(d)
  dir.create(file.path(d, "stage"))
  dir.create(file.path(d, "store"))
  writeLines("read two", file.path(d, "store", "real_R2.fastq.gz"))
  fq2 <- file.path(d, "stage", "S1_preprocess_R2.fastq.gz")
  file.symlink(file.path(d, "store", "real_R2.fastq.gz"), fq2)
  run_fake(d, f, fq2 = fq2)
  x <- file.path(d, "x")
  dir.create(x)
  utils::untar(file.path(d, "out", "S1_reads.tar.gz"), exdir = x)
  expect_setequal(list.files(x, recursive = TRUE), c("R1.fastq.gz", "S1_preprocess_R2.fastq.gz"))
  expect_equal(unname(tools::md5sum(file.path(x, "R1.fastq.gz"))),
               unname(tools::md5sum(file.path(d, "R1.fastq.gz"))))
  expect_equal(Sys.readlink(file.path(x, "S1_preprocess_R2.fastq.gz")), "")
  expect_equal(readLines(file.path(x, "S1_preprocess_R2.fastq.gz")), "read two")
})

test_that("a failed reads archive is logged and does not stop the run", {
  skip_if(Sys.info()[["effective_user"]] == "root")
  d <- withr::local_tempdir()
  f <- fake_mitoz(d)
  fq2 <- file.path(d, "R2.fastq.gz")
  writeLines("x", fq2)
  Sys.chmod(fq2, "000")
  expect_no_error(run_fake(d, f, fq2 = fq2))
  out <- file.path(d, "out")
  expect_setequal(list.files(out), c("S1_assembly_1.fasta", "S1_summary.txt",
                                     "S1_reads.tar.gz", "assembler.log.txt", "opts.txt"))
  expect_true(any(grepl("could not archive the reads",
                        readLines(file.path(out, "assembler.log.txt")))))
  expect_gt(file.size(file.path(out, "S1_reads.tar.gz")), 0)
  expect_identical(utils::untar(file.path(out, "S1_reads.tar.gz"), list = TRUE), character(0))
  Sys.chmod(fq2, "644")
})

test_that("read length is the longest of the first 10000 R1 reads", {
  d <- withr::local_tempdir()
  fq <- fake_reads(d, c(rep(100L, 9998L), 151L, 120L, 300L))
  expect_equal(.mitoz_read_length(fq), 151L)
})

test_that("fast search miss is rescued by a slow search retry", {
  d <- withr::local_tempdir()
  f <- fake_mitoz(d, assemble_ok = FALSE, slow_ok = TRUE,
                  fa = ">k39_4 topology=linear\nAC\n>k39_9 topology=circular\nGT\n")
  run_fake(d, f, genetic_code = 5L, extra = "--assembler megahit --clade Mollusca")
  out <- file.path(d, "out")
  expect_equal(readLines(file.path(out, "S1_assembly_1.fasta")),
               c(">S1.1.1 linear", "AC", ">S1.1.2 circular", "GT"))
  a <- calls(f)
  second <- a[(which(a == "---")[1] + 1):length(a)]
  expect_equal(second[1], "findmitoscaf")
  val <- function(flag) second[which(second == flag) + 1]
  expect_true("--slow_search" %in% second)
  expect_true("--skip_read_mapping" %in% second)
  expect_equal(val("--clade"), "Mollusca")
  expect_equal(val("--requiring_taxa"), "Chordata")
  expect_equal(val("--genetic_code"), "5")
  expect_equal(val("--thread_number"), "4")
  expect_match(val("--fastafile"), "megahit_out/final.contigs.fa.reformatted.fa$")
  log <- readLines(file.path(out, "assembler.log.txt"))
  expect_true(any(grepl("fast search found no mitogenome; tried the slow search", log)))
  expect_true(any(grepl("slow search found a mitogenome", log)))
})

test_that("no slow search retry when the user already asked for it", {
  d <- withr::local_tempdir()
  f <- fake_mitoz(d, assemble_ok = FALSE, slow_ok = TRUE)
  run_fake(d, f, extra = "--assembler megahit --slow_search")
  expect_false("findmitoscaf" %in% calls(f))
  expect_equal(readLines(file.path(d, "out", "S1_assembly_0.fasta")), ">No assembly found")
})

test_that("fast and slow search both missing gives the No-assembly placeholder", {
  d <- withr::local_tempdir()
  f <- fake_mitoz(d, assemble_ok = FALSE, slow_ok = FALSE)
  run_fake(d, f)
  out <- file.path(d, "out")
  expect_true("findmitoscaf" %in% calls(f))
  expect_equal(readLines(file.path(out, "S1_assembly_0.fasta")), ">No assembly found")
  expect_setequal(list.files(out), c("S1_assembly_0.fasta", "S1_summary.txt",
                                     "S1_reads.tar.gz", "assembler.log.txt", "opts.txt"))
  expect_true(any(grepl("slow search found nothing",
                        readLines(file.path(out, "assembler.log.txt")))))
})

test_that(".mitoz_bin finds the native env before conda", {
  withr::local_options(MitoPilot.mitoz_bin = NULL)
  withr::local_envvar(MITOPILOT_NATIVE_PREFIX = "/np")
  expect_equal(.mitoz_bin("mitoz"), "/np/envs/mitoz/bin")
  withr::local_options(MitoPilot.mitoz_bin = "/fake")
  expect_equal(.mitoz_bin("mitoz"), "/fake")
})

test_that("path_offset shifts the MitoZ path number", {
  d <- withr::local_tempdir()
  f <- fake_mitoz(d)
  run_fake(d, f, path_offset = 200L)
  out <- file.path(d, "out")
  expect_true(file.exists(file.path(out, "S1_assembly_201.fasta")))
  expect_false(file.exists(file.path(out, "S1_assembly_1.fasta")))
  expect_equal(readLines(file.path(out, "S1_assembly_201.fasta")),
               c(">S1.201.1 circular", "ACGTACGT"))
})

test_that("path_offset leaves the empty-result placeholder at path 0", {
  d <- withr::local_tempdir()
  mitoz_format_assemblies(file.path(d, "missing.fa"), "ID", d, path_offset = 300L)
  expect_equal(readLines(file.path(d, "ID_assembly_0.fasta")), ">No assembly found")
})
