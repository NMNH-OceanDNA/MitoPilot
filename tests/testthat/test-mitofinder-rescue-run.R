test_that("no first-pass assembly means skipped, and nothing is run", {
  d <- withr::local_tempdir()
  res <- mitofinder_rescue(d, "S1", ref_gb = "x.gb", genetic_code = 5,
                           mitofinder = "/nonexistent/mitofinder")
  expect_equal(res$status, "skipped")
  expect_true(is.na(res$final_dir))
})

test_that("assembly link is resolved for any assembler, dangling link is NA", {
  d <- withr::local_tempdir()
  expect_true(is.na(rescue_assembly_file(d, "S1")))
  fa <- file.path(d, "contigs.fa"); writeLines(c(">c1", "ACGT"), fa)
  for (a in c("megahit", "metaspades", "idba")) {
    lnk <- file.path(d, paste0("S1_link_", a, ".scafSeq"))
    file.symlink(fa, lnk)
    expect_equal(normalizePath(rescue_assembly_file(d, "S1")), normalizePath(fa))
    unlink(lnk)
  }
  file.symlink(file.path(d, "gone.fa"), file.path(d, "S1_link_megahit.scafSeq"))
  expect_true(is.na(rescue_assembly_file(d, "S1")))
})

test_that("stand-in blast folder forwards everything and adds the task only when absent", {
  real <- withr::local_tempdir(); out <- withr::local_tempdir()
  writeLines(c("#!/bin/bash", 'echo "$@"'), file.path(real, "blastn"))
  writeLines(c("#!/bin/bash", "echo mk"), file.path(real, "makeblastdb"))
  Sys.chmod(list.files(real, full.names = TRUE), "755")
  stub <- rescue_blast_stub(file.path(out, "blast_bin"), real)
  expect_match(stub, "/$")
  expect_equal(system2(file.path(stub, "blastn"), c("-db", "x"), stdout = TRUE),
               "-task blastn -db x")
  expect_equal(system2(file.path(stub, "blastn"), c("-task", "megablast", "-db", "x"), stdout = TRUE),
               "-task megablast -db x")
  expect_equal(system2(file.path(stub, "makeblastdb"), stdout = TRUE), "mk")
})

test_that("a broken toolchain is reported, not thrown", {
  d <- withr::local_tempdir()
  fa <- file.path(d, "contigs.fa")
  writeLines(c(">k141_1 flag=1 multi=3.0 len=1200", strrep("ACGT", 300)), fa)
  file.symlink(fa, file.path(d, "S1_link_megahit.scafSeq"))
  writeLines(c(">R@COX1", "ACGTACGT"), file.path(d, "contig_id_database.fasta"))
  res <- expect_no_error(mitofinder_rescue(d, "S1", ref_gb = "x.gb", genetic_code = 5,
                                           mitofinder = "/nonexistent/mitofinder"))
  expect_equal(res$status, "error")
  expect_true(file.exists(file.path(d, "rescue", "rescue.log")))
})

test_that("MitoFinder's folder is found beside the program or through a wrapper script", {
  home <- withr::local_tempdir(); bin <- withr::local_tempdir()
  writeLines("blastfolder = default", file.path(home, "Mitofinder.config"))
  writeLines("#!/usr/bin/env python", file.path(home, "mitofinder"))
  expect_equal(mitofinder_home(file.path(home, "mitofinder")), home)
  wrapper <- file.path(bin, "mitofinder")
  writeLines(c("#!/usr/bin/env bash",
               sprintf('exec "/x/envs/mitofinder/bin/python2" "%s/mitofinder" "$@"', home)), wrapper)
  expect_equal(mitofinder_home(wrapper), home)
  expect_equal(mitofinder_home("/nonexistent/mitofinder"), "/nonexistent")
})

test_that("the log names the program that could not be run", {
  d <- withr::local_tempdir()
  fa <- file.path(d, "contigs.fa")
  writeLines(c(">c1", strrep("ACGT", 300)), fa)
  file.symlink(fa, file.path(d, "S1_link_megahit.scafSeq"))
  writeLines(c(">R@COX1", "ACGTACGT"), file.path(d, "contig_id_database.fasta"))
  mitofinder_rescue(d, "S1", ref_gb = "x.gb", genetic_code = 5, mitofinder = "/nonexistent/mitofinder")
  expect_match(paste(readLines(file.path(d, "rescue", "rescue.log")), collapse = "\n"), "makeblastdb")
})

test_that("contig size limits are read from the user's MitoFinder options", {
  expect_equal(rescue_size_limits(""), c(1000, 25000))
  expect_equal(rescue_size_limits("null"), c(1000, 25000))
  expect_equal(rescue_size_limits("--megahit --max-contig-size 30000"), c(1000, 30000))
  expect_equal(rescue_size_limits("--min-contig-size=500 --max-contig-size  40000 -t arwen"), c(500, 40000))
  expect_equal(rescue_size_limits("--max-contig 2"), c(1000, 25000))
})
