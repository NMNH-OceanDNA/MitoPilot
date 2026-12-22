# Run reports read from trimmed real Nextflow 25.10 logs in fixtures/runs.

fx <- function(name) test_path("fixtures", "runs", paste0(name, ".nextflow.log"))

# A project with one log per fixture under .runs/nextflow/<base>.nextflow.log
local_runs_project <- function(logs, env = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = env)
  dir.create(run_dir(d, "nextflow"), recursive = TRUE)
  for (b in names(logs)) file.copy(fx(logs[[b]]), file.path(run_dir(d, "nextflow"), paste0(b, ".nextflow.log")))
  d
}

test_that("run_basename and run_dir name the run files", {
  t <- as.POSIXct("2026-09-29 15:10:05")
  expect_equal(run_basename("Assemble", t), "assemble_2026-09-29_15-10-05")
  expect_equal(run_basename(c("annotate", "assemble"), t), "annotate_2026-09-29_15-10-05")
  expect_equal(run_dir("/p", "logs"), file.path("/p", ".runs", "logs"))
  expect_equal(run_base_time("assemble_2026-09-29_15-10-05"), t)
})

test_that("nf_log_facts reads a clean run", {
  f <- nf_log_facts(fx("clean"))
  expect_equal(f$run, "suspicious_boltzmann")
  expect_equal(f$version, "25.10.6")
  expect_equal(f$entry, "WF1")
  expect_true(f$finished)
  expect_false(f$fatal)
  expect_true(is.na(f$error))
  expect_equal(f$stats[["succeeded"]], 152L)
  expect_equal(nrow(f$tasks), 0L)
  expect_true("SRR22396640" %in% f$samples)
  expect_equal(format(f$started, "%m-%d %H:%M:%S"), "09-08 12:51:07")
  expect_equal(as.numeric(difftime(f$ended, f$started, units = "secs")), 590, tolerance = 1)
})

test_that("nf_log_facts lists failed tasks with sample, step, exit, and cause", {
  d <- withr::local_tempdir()
  log <- file.path(d, "x.nextflow.log")
  wd <- file.path(d, "work", "d2", "72503c")
  dir.create(wd, recursive = TRUE)
  writeLines(c("GetOrganelle started", "", "Error: no seed reads found"), file.path(wd, ".command.err"))
  writeLines(sub("/proj/work/d2/72503c679596dd6924b430de3fc501", wd, readLines(fx("failures")),
    fixed = TRUE), log)
  f <- nf_log_facts(log)
  expect_equal(nrow(f$tasks), 1L)
  expect_equal(f$tasks$sample, "t2_MG676469_1")
  expect_equal(f$tasks$step, "assemble")
  expect_equal(f$tasks$exit, "2")
  expect_equal(f$tasks$cause, "the tool stopped with an error")
  expect_equal(f$tasks$stderr, "Error: no seed reads found")
  expect_equal(f$stats[["ignored"]], 1L)

  a <- nf_log_facts(fx("annotate_failures"))
  expect_equal(a$entry, "WF2")
  expect_equal(a$tasks$item, "SRR22396794.1.1")
  expect_equal(a$tasks$sample, "SRR22396794")
  expect_equal(a$samples, "SRR22396794")
})

test_that("a fatal error counts as a finish even with no Goodbye", {
  f <- nf_log_facts(fx("fatal"))
  expect_true(f$fatal)
  expect_true(f$finished)
  expect_equal(f$error, "Missing process or function getAt([0])")
  d <- withr::local_tempdir()
  l <- file.path(d, "l.log")
  writeLines(c("Jul-15 13:19:58.512 [main] ERROR nextflow.cli.Launcher - Unable to acquire lock on session with ID 1"), l)
  expect_true(nf_log_facts(l)$fatal)
  expect_match(nf_log_facts(l)$error, "Unable to acquire lock")
})

test_that("an unfinished, empty, or garbled log is not finished and does not error", {
  expect_false(nf_log_facts(fx("unfinished"))$finished)
  d <- withr::local_tempdir()
  e <- file.path(d, "e.log"); file.create(e)
  g <- file.path(d, "g.log"); writeBin(as.raw(c(0xff, 0xfe, 0x0a, 0x00, 0x41, 0x0a)), g)
  for (l in c(e, g, file.path(d, "missing.log"))) {
    f <- nf_log_facts(l)
    expect_false(f$finished)
    expect_false(f$readable)
    expect_equal(nrow(f$tasks), 0L)
  }
})

test_that("tag_sample strips path, scaffold, and accession suffixes", {
  expect_equal(tag_sample(c("S1", "S1.2", "S1.1.1", "S1.1.1.NC_062373.1", "t2_MG6_1")),
    c("S1", "S1", "S1", "S1", "t2_MG6_1"))
  expect_equal(tag_sample(c("S.1.1", "S.1.1.1"), ids = c("S", "S.1")), c("S.1", "S.1"))
})

test_that("a generic exit cause is refined from the task log", {
  d <- withr::local_tempdir()
  expect_equal(task_log_cause(d), "")
  writeLines(c("Traceback (most recent call last):", "MemoryError", "tar: Exiting with failure status"),
    file.path(d, ".command.log"))
  expect_match(task_log_cause(d), "out of memory")
  writeLines("write error: No space left on device", file.path(d, ".command.log"))
  expect_match(task_log_cause(d), "disk space")
  writeLines("Error: no seed reads found", file.path(d, ".command.log"))
  expect_equal(task_log_cause(d), "")

  log <- file.path(d, "x.nextflow.log")
  writeLines("MemoryError", file.path(d, ".command.log"))
  writeLines(sub("/proj/work/d2/72503c679596dd6924b430de3fc501", d, readLines(fx("failures")),
    fixed = TRUE), log)
  expect_match(nf_log_facts(log)$tasks$cause, "out of memory")
})

test_that("failed tasks and their output are saved with the report", {
  d <- withr::local_tempdir()
  wd <- file.path(d, "work", "ab")
  dir.create(wd, recursive = TRUE)
  writeLines(c("line 1", "say \"hi\"\tthere"), file.path(wd, ".command.log"))
  tasks <- data.frame(sample = c("s1", "s2"), step = "assemble", exit = c("2", "140"),
    cause = c("a \"quoted\" cause", "killed"), tries = c(1L, 2L),
    workdir = c(wd, file.path(d, "gone")), stderr = "", stringsAsFactors = FALSE)
  expect_null(read_run_tasks(d, "assemble_x"))
  write_run_tasks(d, "assemble_x", tasks[0, ])
  expect_null(read_run_tasks(d, "assemble_x"))
  write_run_tasks(d, "assemble_x", tasks)
  t <- read_run_tasks(d, "assemble_x")
  expect_equal(t$sample, c("s1", "s2"))
  expect_equal(t$cause, tasks$cause)
  expect_equal(t$log, c("1.log", ""))
  expect_equal(readLines(file.path(run_tasks_dir(d, "assemble_x"), "1.log")),
    c("line 1", "say \"hi\"\tthere"))
  write_run_tasks(d, "assemble_x", tasks[1, ], kind = "samples")
  expect_equal(read_run_tasks(d, "assemble_x", "samples")$log, "1.log")
  expect_equal(nrow(read_run_tasks(d, "assemble_x")), 2L)
})

test_that("tables are backfilled for a report written before they existed", {
  d <- withr::local_tempdir()
  wd <- file.path(d, "work", "d2", "72503c")
  dir.create(wd, recursive = TRUE)
  dir.create(run_dir(d, "nextflow"), recursive = TRUE)
  dir.create(run_dir(d, "reports"))
  writeLines("assembler output", file.path(wd, ".command.log"))
  writeLines(sub("/proj/work/d2/72503c679596dd6924b430de3fc501", wd, readLines(fx("failures")),
    fixed = TRUE), file.path(run_dir(d, "nextflow"), "assemble_x.nextflow.log"))
  writeLines(c("MitoPilot run report", "",
    "Failed tasks (sample | step | exit | likely cause | last error | work dir):",
    paste("s9 | assemble | 140 | killed; tried 2 times | a | b |", wd), "",
    "Failed samples (sample | note):", "t2_MG676469_1 | failed assembly", "none | -"),
    run_report_paths(d, "assemble_x")[["txt"]])
  backfill_run_tasks(d, "assemble_x")
  t <- read_run_tasks(d, "assemble_x")
  expect_equal(unlist(t[1, ], use.names = FALSE), c("s9", "assemble", "140", "killed", "2", wd, "1.log"))
  s <- read_run_tasks(d, "assemble_x", "samples")
  expect_equal(s$step, c("assemble", "-"))
  expect_equal(s$cause, c("failed assembly", ""))
  expect_equal(s$log, c("1.log", ""))
})

test_that("a failed sample is matched to the last task it reached", {
  att <- data.frame(name = c("WF1:A:assemble (S1)", "WF1:C:coverage (S10)", "WF2:curate (S1.1.1)",
    "WF2:validate (S1)", "WF2:blast (S1.1.2.NC_1)"), exit = "0", workdir = paste0("/w/", 1:5),
    stringsAsFactors = FALSE)
  expect_equal(sample_last_task(att[1:2, ], c("S1", "S10", "S2"), "")$step, c("assemble", "coverage", "-"))
  u <- sample_last_task(att, c("S1.1.1", "S1.1.2"), "", units = TRUE)
  expect_equal(u$step, c("validate", "blast"))
  expect_equal(u$workdir, c("/w/4", "/w/5"))
})

test_that("exit codes map to a likely cause", {
  expect_match(nf_exit_cause(137L), "out of memory")
  expect_match(nf_exit_cause(140L), "scheduler")
  expect_match(nf_exit_cause(NA), "no exit status")
  expect_equal(nf_exit_cause(1L), "the tool stopped with an error")
})

test_that("run_report classifies the result", {
  d <- local_runs_project(c(
    assemble_2026 = "clean", assemble_2027 = "failures", assemble_2028 = "fatal",
    annotate_2029 = "unfinished"))
  log <- function(b) file.path(run_dir(d, "nextflow"), paste0(b, ".nextflow.log"))
  expect_equal(run_report(d, log("assemble_2026"))$meta$result, "finished")
  expect_equal(run_report(d, log("assemble_2027"))$meta$result, "failures")
  expect_equal(run_report(d, log("assemble_2028"))$meta$result, "failed")
  expect_equal(run_report(d, log("assemble_2026"), exit_status = 1L)$meta$result, "failed")
  expect_equal(run_report(d, log("annotate_2029"), exit_status = 130L, how = "stopped")$meta$result,
    "stopped")

  r <- run_report(d, log("assemble_2027"))
  expect_setequal(names(r$meta), RUN_META_FIELDS)
  expect_equal(r$meta$workflow, "assemble")
  expect_equal(r$meta$entry, "WF1")
  expect_equal(r$meta$exit_status, 0L)
  expect_equal(r$meta$n_failed_tasks, 1L)
  expect_equal(r$meta$n_samples, 1L)
  expect_equal(r$meta$launch, "app")
  expect_equal(r$meta$nextflow_version, "25.10.6")
  expect_match(r$text, "t2_MG676469_1 | assemble | 2 | the tool stopped with an error", fixed = TRUE)
  expect_match(r$text, "Result:    Finished with failures, exit status 0", fixed = TRUE)

  f <- run_report(d, log("assemble_2028"))
  expect_equal(f$meta$exit_status, 1L)
  expect_match(f$text, "Error:     Missing process", fixed = TRUE)
})

test_that("the scheduler log trailer gives the exit status and marks a job", {
  d <- local_runs_project(c(annotate_2026 = "unfinished"))
  dir.create(run_dir(d, "logs")); dir.create(run_dir(d, "jobs"))
  writeLines("#!/bin/sh", file.path(run_dir(d, "jobs"), "annotate_2026.sh"))
  writeLines(c("--- job ---", "[MitoPilot] nextflow exited with status 143"),
    file.path(run_dir(d, "logs"), "annotate_2026.log"))
  expect_equal(read_exit_trailer(d, "annotate_2026"), 143L)
  r <- run_report(d, file.path(run_dir(d, "nextflow"), "annotate_2026.nextflow.log"))
  expect_equal(r$meta$result, "failed")
  expect_equal(r$meta$exit_status, 143L)
  expect_equal(r$meta$launch, "job")
  expect_equal(sync_run_reports(d), "annotate_2026")
})

test_that("a garbled log still gives a report when the exit status is known", {
  d <- withr::local_tempdir()
  dir.create(run_dir(d, "nextflow"), recursive = TRUE)
  l <- file.path(run_dir(d, "nextflow"), "assemble_2026-09-29_10-00-00.nextflow.log")
  writeBin(as.raw(c(0xff, 0xfe, 0x0a)), l)
  r <- run_report(d, l, exit_status = 1L)
  expect_equal(r$meta$result, "failed")
  expect_equal(r$meta$started, "2026-09-29 10:00:00")
  expect_match(r$text, "(could not be read)", fixed = TRUE)
})

test_that("run_failed_samples lists Failed rows stamped inside the run", {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  on.exit(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "CREATE TABLE assemble(ID TEXT, assemble_switch INT, assemble_notes TEXT, time_stamp INT)")
  DBI::dbExecute(con, "INSERT INTO assemble VALUES ('NEW', 3, 'failed assembly', 200),
    ('OLD', 3, 'x', 50), ('OK', 2, NULL, 200), ('LATE', 3, 'y', 900)")
  DBI::dbExecute(con, "CREATE TABLE annotate(ID TEXT, path INT, scaffold INT, annotate_switch INT,
    annotate_notes TEXT, time_stamp INT)")
  DBI::dbExecute(con, "INSERT INTO annotate VALUES ('A', 1, 2, 3, NULL, 150)")
  DBI::dbExecute(con, "CREATE TABLE old(ID TEXT)")
  bad <- run_failed_samples(con, "assemble", 100, 500)
  expect_equal(bad$ID, "NEW")
  expect_equal(bad$note, "failed assembly")
  expect_equal(run_failed_samples(con, "annotate", 100, 500)$ID, "A.1.2")
  expect_equal(nrow(run_failed_samples(NULL, "assemble", 100)), 0L)
  expect_equal(nrow(run_failed_samples(con, "assemble", NA)), 0L)
  DBI::dbExecute(con, "ALTER TABLE assemble RENAME COLUMN time_stamp TO ts")
  expect_equal(nrow(run_failed_samples(con, "assemble", 100, 500)), 0L)
})

test_that("failed samples from the project DB land in the report", {
  d <- local_runs_project(c(assemble_2026 = "clean"))
  log <- file.path(run_dir(d, "nextflow"), "assemble_2026.nextflow.log")
  start <- as.numeric(nf_log_facts(log)$started)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  DBI::dbExecute(con, "CREATE TABLE assemble(ID TEXT, assemble_switch INT, assemble_notes TEXT, time_stamp INT)")
  DBI::dbExecute(con, "INSERT INTO assemble VALUES (?, 3, 'no seed reads', ?)",
    params = list("SRR22396640", start + 2))
  DBI::dbDisconnect(con)
  r <- run_report(d, log)
  expect_equal(r$meta$result, "failures")
  expect_equal(r$meta$n_failed_samples, 1L)
  expect_match(r$text, "SRR22396640 | no seed reads", fixed = TRUE)
})

test_that("sync writes each finished run once and list_run_reports filters by workflow", {
  d <- local_runs_project(c(
    "assemble_2026-09-01_10-00-00" = "clean",
    "assemble_2026-09-02_10-00-00" = "failures",
    "annotate_2026-09-03_10-00-00" = "annotate_failures",
    "annotate_2026-09-04_10-00-00" = "unfinished"))
  w <- sync_run_reports(d)
  expect_setequal(w, c("assemble_2026-09-01_10-00-00", "assemble_2026-09-02_10-00-00",
    "annotate_2026-09-03_10-00-00"))
  expect_true(file.exists(file.path(run_dir(d, "reports"), "assemble_2026-09-01_10-00-00_report.txt")))
  expect_equal(sync_run_reports(d), character(0))

  a <- list_run_reports(d, "assemble")
  expect_equal(a$base, c("assemble_2026-09-02_10-00-00", "assemble_2026-09-01_10-00-00"))
  expect_equal(a$result, c("failures", "finished"))
  expect_type(a$n_failed_tasks, "integer")
  expect_true(all(file.exists(a$report)))

  n <- list_run_reports(d, "annotate")
  expect_equal(n$result, c("unfinished", "failures"))
  expect_true(is.na(n$report[1]))
  expect_equal(n$started[1], "2026-09-04 10:00:00")
  expect_equal(nrow(list_run_reports(d)), 4L)
})

test_that("a project with no .runs/ gives empty results, never an error", {
  d <- withr::local_tempdir()
  expect_equal(sync_run_reports(d), character(0))
  l <- list_run_reports(d, "assemble")
  expect_equal(nrow(l), 0L)
  expect_true(all(c(RUN_META_FIELDS, "report") %in% names(l)))
  expect_false(dir.exists(run_dir(d)))
})

test_that("nextflow_cmd logs to .runs/nextflow and resumes only with a Nextflow cache", {
  d <- withr::local_tempdir()
  cmd <- nextflow_cmd("assemble", path = d, source = "main.nf", base = "assemble_x")
  expect_equal(cmd[2], file.path(d, ".runs", "nextflow", "assemble_x.nextflow.log"))
  expect_false("-resume" %in% cmd)
  expect_false(dir.exists(run_dir(d)))
  dir.create(file.path(d, ".logs")); file.create(file.path(d, ".logs", "nextflow.log"))
  expect_false("-resume" %in% nextflow_cmd("assemble", path = d, source = "main.nf"))
  dir.create(file.path(d, ".nextflow", "cache"), recursive = TRUE)
  cmd <- nextflow_cmd("annotate", path = d, source = "main.nf")
  expect_true("-resume" %in% cmd)
  expect_match(cmd[2], "annotate_\\d{4}-\\d{2}-\\d{2}_\\d{2}-\\d{2}-\\d{2}\\.nextflow\\.log$")
  expect_true("WF2" %in% cmd)
})

test_that("sif_prebuild_lines builds a registry image where Nextflow looks for it", {
  d <- withr::local_tempdir()
  expect_null(sif_prebuild_lines(d))
  writeLines(c("singularity {", "  enabled = true", "}", "  container = 'me/tool:1.0'"), file.path(d, ".config"))
  s <- sif_prebuild_lines(d)
  expect_true(any(grepl("work/singularity", s, fixed = TRUE)))
  expect_true(any(grepl('img="$img_dir/me-tool-1.0.img"', s, fixed = TRUE)))
  expect_true(any(grepl("docker://me/tool:1.0", s, fixed = TRUE)))
  expect_true(any(grepl("-mem 8G", s, fixed = TRUE)))
  writeLines(c("singularity {", "}", "  container = '/path/x.sif'"), file.path(d, ".config"))
  expect_null(sif_prebuild_lines(d))
  writeLines(c("docker {", "}", "  container = 'me/tool:1.0'"), file.path(d, ".config"))
  expect_null(sif_prebuild_lines(d))
  h <- hydra_submission_script("nextflow run x", "j", "/tmp/j.log", nxf_ver = NA, prebuild = s)
  expect_lt(which(h == s[1]), which(h == "nextflow run x"))
})

test_that("submit scripts end by echoing and returning Nextflow's exit status", {
  for (s in list(submission_script("slurm", NULL, "nextflow run x", "j", "/tmp/j.log", nxf_ver = NA),
                 hydra_submission_script("nextflow run x", "j", "/tmp/j.log", nxf_ver = NA))) {
    i <- which(s == "nextflow run x")
    expect_equal(s[i + 1], "status=$?")
    expect_equal(s[i + 2], 'echo "[MitoPilot] nextflow exited with status $status"')
    expect_equal(utils::tail(s, 1), "exit $status")
  }
})

test_that("sync skips the live run, rewrites a broken report, and waits for a job's trailer", {
  b1 <- "assemble_2026-09-01_10-00-00"; b2 <- "assemble_2026-09-02_10-00-00"
  d <- local_runs_project(stats::setNames(c("clean", "clean"), c(b1, b2)))
  expect_equal(sync_run_reports(d, skip = b1), b2)
  expect_equal(sync_run_reports(d), b1)

  file.create(run_report_paths(d, b1)[["dcf"]])
  expect_equal(sync_run_reports(d), b1)

  b3 <- "annotate_2026-09-03_10-00-00"
  file.copy(fx("clean"), file.path(run_dir(d, "nextflow"), paste0(b3, ".nextflow.log")))
  dir.create(run_dir(d, "jobs")); dir.create(run_dir(d, "logs"))
  writeLines(c("nextflow run x", nf_exit_trailer()), file.path(run_dir(d, "jobs"), paste0(b3, ".sh")))
  expect_equal(sync_run_reports(d), character(0))
  writeLines(c("[MitoPilot] nextflow exited with status 1", "--- MitoPilot job done ---"),
             file.path(run_dir(d, "logs"), paste0(b3, ".log")))
  expect_equal(sync_run_reports(d), b3)
  r <- list_run_reports(d, "annotate")
  expect_equal(r$result, "failed")
  expect_equal(r$launch, "job")
})

test_that("a job's id is read from the jobID line of its scheduler log", {
  d <- withr::local_tempdir()
  dir.create(run_dir(d, "logs"), recursive = TRUE)
  expect_true(is.na(run_job_id(d, "assemble_2026")))
  writeLines("+ Mon job assemble_2026 started in sThC.q with jobID=4242 on compute-1",
    file.path(run_dir(d, "logs"), "assemble_2026.log"))
  expect_equal(run_job_id(d, "assemble_2026"), "4242")
})

test_that("scheduler replies classify a job as alive, gone, or unknown", {
  expect_true(job_alive_from("squeue", "123 main  job  R", 0L))
  expect_false(job_alive_from("squeue", character(0), 0L))
  expect_false(job_alive_from("squeue", "slurm_load_jobs error: Invalid job id specified", 1L))
  expect_true(job_alive_from("qstat", c("job_number: 123", "sge_o_home: /home/x"), 0L))
  expect_false(job_alive_from("qstat", "Following jobs do not exist:", 1L))
  expect_true(is.na(job_alive_from("qstat", "error: commlib error", 1L)))
  expect_true(job_alive_from("bjobs", "123 me RUN normal", 0L))
  expect_false(job_alive_from("bjobs", "Job <123> is not found", 255L))
  expect_true(is.na(job_alive(NA_character_)))
})

test_that("a job the scheduler no longer has gets a killed report", {
  b <- "assemble_2026-09-04_10-00-00"
  d <- local_runs_project(stats::setNames("unfinished", b))
  dir.create(run_dir(d, "jobs")); dir.create(run_dir(d, "logs"))
  writeLines(c("nextflow run x", nf_exit_trailer()), file.path(run_dir(d, "jobs"), paste0(b, ".sh")))
  writeLines("+ Mon job started in sThC.q with jobID=77 on compute-1",
    file.path(run_dir(d, "logs"), paste0(b, ".log")))

  local_mocked_bindings(job_alive = function(id) TRUE)
  expect_equal(sync_run_reports(d), character(0))
  local_mocked_bindings(job_alive = function(id) NA)
  expect_equal(sync_run_reports(d), character(0))
  local_mocked_bindings(job_alive = function(id) { expect_equal(id, "77"); FALSE })
  expect_equal(sync_run_reports(d), b)
  r <- list_run_reports(d, "assemble")
  expect_equal(r$result, "killed")
  expect_true(is.na(r$exit_status))
  expect_equal(r$launch, "job")
  txt <- readLines(run_report_paths(d, b)[["txt"]])
  expect_true(any(grepl("Result:    Killed", txt, fixed = TRUE)))
  expect_match(run_result_html("killed"), "mp-pill-danger")
})

test_that("a task that ends cleanly without its results is labelled as a likely scheduler stop", {
  d <- withr::local_tempdir()
  log <- file.path(d, "x.nextflow.log")
  writeLines(c(
    "Dec-16 18:12:38.100 [Task monitor] DEBUG n.processor.TaskPollingMonitor - Task completed > TaskHandler[jobId: 1; id: 2; name: WF1:ASSEMBLE:assemble (S1); status: COMPLETED; exit: 0; error: -; workDir: /proj/work/a9/76c612]",
    "Dec-16 18:12:38.153 [TaskFinalizer-9] INFO  nextflow.processor.TaskProcessor - [a9/76c612] NOTE: Missing output file(s) `S1/assemble/default/S1_assembly_*.fasta` expected by process `WF1:ASSEMBLE:assemble (S1)` -- Error is ignored"
  ), log)
  t <- nf_log_facts(log)$tasks
  expect_equal(t$exit, "0")
  expect_match(t$cause, "time limit")
})

test_that("a scheduler is blamed only for its own jobs, and a task index is not a sample", {
  d <- withr::local_tempdir()
  log <- file.path(d, "x.nextflow.log")
  wd <- file.path(d, "wd")
  dir.create(wd)
  writeLines("Failed to connect to eutils.ncbi.nlm.nih.gov", file.path(wd, ".command.err"))
  facts <- function(job, workdir, tag = "2", ids = NULL) {
    writeLines(c(
      paste0("Dec-22 00:54:03.100 [Task monitor] DEBUG n.processor.TaskPollingMonitor - Task completed > TaskHandler[",
             job, "id: 2; name: WF1:BLAST_REF_FETCH:blast_ref_fetch (", tag, "); status: COMPLETED; exit: 0; error: -; workDir: ",
             workdir, "]"),
      paste0("Dec-22 00:54:03.118 [TaskFinalizer-1] INFO  nextflow.processor.TaskProcessor - [a7/430bae] NOTE: Missing output file(s) `ref_*` expected by process `WF1:BLAST_REF_FETCH:blast_ref_fetch (",
             tag, ")` -- Error is ignored")), log)
    nf_log_facts(log, ids)$tasks
  }
  none <- file.path(d, "gone")
  local <- facts("", none)
  expect_equal(local$cause, "the tool ended without writing its results")
  expect_equal(local$sample, "-")
  expect_match(facts("jobId: 7; ", none)$cause, "time limit")
  # a job that says what went wrong was not cut off
  expect_equal(facts("jobId: 7; ", wd)$cause, "the tool ended without writing its results")
  expect_equal(facts("", none, "S1", "S1")$sample, "S1")
  expect_equal(facts("", none, "2", c("S1", "2"))$sample, "2")
})

test_that("a failed R task shows its error, not 'Execution halted'", {
  d <- withr::local_tempdir()
  err <- function(...) { writeLines(c(...), file.path(d, ".command.err")); task_err_tail(d) }
  expect_equal(err("Loading", "Error in f(x) : ", "  unused argument (cmd = \"y\")", "Calls: <Anonymous> -> g",
                   "Execution halted"), "Error in f(x) : unused argument (cmd = \"y\")")
  expect_equal(err("Error in `dplyr::filter()`:", "i In argument: `type`.", "Caused by error:",
                   "! object 'type' not found", "Backtrace:", "  1. a::b()", "Warning message:", "In h() : odd",
                   "Execution halted"),
               "Error in `dplyr::filter()`: i In argument: `type`. Caused by error: ! object 'type' not found")
  # an earlier, handled error is not the one that ended the task
  expect_equal(err("Error: first", "went on", "Error: no seed reads found", "Execution halted"), "Error: no seed reads found")
  expect_equal(err("stopped here", "Execution halted"), "stopped here")
  expect_equal(err("Execution halted"), "Execution halted")
  expect_equal(err("Error: old", "tool gave up"), "tool gave up")
  expect_lt(nchar(err(paste("Error:", strrep("x", 2000)), "Execution halted")), 510)
  # any other last line is cut the same way
  expect_equal(err(strrep("x", 2000)), paste0(strrep("x", 500), "..."))
})

test_that("samples that only had a queued search cleared are not counted", {
  d <- withr::local_tempdir()
  log <- file.path(d, "x.nextflow.log")
  sub <- function(p) paste0("Dec-22 02:05:02.763 [Task submitter] INFO  nextflow.Session - [c8/6e3ca4] Submitted process > WF1:", p)
  writeLines(c(sub("BLAST_REDO:redo_db (DONE1)"), sub("BLAST_REDO:redo_db (S1)"), sub("BLAST_REDO:redo_db (S2)"),
    sub("BLAST_GENBANK:blast_genbank (S1.1)"),
    "Dec-22 02:09:08.708 [main] INFO  nextflow.Nextflow - Searched GenBank again: S1, S2"), log)
  f <- nf_log_facts(log)
  # S2's search was stopped before its first task
  expect_equal(f$samples, c("S1", "S2"))
  expect_equal(f$searched, c("S1", "S2"))
})

test_that("the Hydra template asks for the medium queues", {
  txt <- readLines(system.file("config.NMNH_Hydra", package = "MitoPilot"))
  opts <- grep("-l mres=${opts.memory", txt, fixed = TRUE, value = TRUE)
  expect_length(opts, 2)
  expect_match(opts[grepl("himem", opts)], "-q mThM.q ", fixed = TRUE)
  expect_match(opts[!grepl("himem", opts)], "-q mThC.q ", fixed = TRUE)
})

join_db <- function(env = parent.frame()) {
  con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
  withr::defer(DBI::dbDisconnect(con), envir = env)
  DBI::dbExecute(con, "CREATE TABLE assemble (ID TEXT, assemble_switch INTEGER, assemble_notes TEXT,
    join_notes TEXT, time_stamp INTEGER)")
  DBI::dbExecute(con, "CREATE TABLE assemblies (ID TEXT, path INTEGER, scaffold INTEGER, ignore INTEGER)")
  add <- function(id, state, jn, ts, paths, scaf, ign, an = NA_character_) {
    DBI::dbExecute(con, "INSERT INTO assemble VALUES (?, ?, ?, ?, ?)", params = list(id, state, an, jn, ts))
    if (length(paths)) DBI::dbWriteTable(con, "assemblies",
      data.frame(ID = id, path = paths, scaffold = scaf, ignore = ign), append = TRUE)
  }
  add("JA", 2L, "Joined 3 contigs in this order: 1 (reversed), 2, 3.\nGaps: none.", 200,
      c(0, 1, 1, 1), c(0, 1, 2, 3), c(0, 1, 1, 1))
  add("JB", 2L, NA, 200, c(0, 1, 1), c(0, 1, 2), c(0, 1, 1))
  add("DEC", 2L, "Not joined: the contigs match different GenBank references.", 200, c(1, 1), 1:2, 0L)
  add("FAIL", 3L, "Scaffold join failed. The task produced no outcome file.", 200, c(1, 1), 1:2, 0L,
      an = "Output contains disconnected contigs")
  add("CONS", 2L, NA, 200, c(0, 1, 2), c(0, 1, 1), c(0, 1, 1))
  add("OLD", 2L, "Joined 2 contigs in this order: 1, 2.", 50, c(0, 1, 1), c(0, 1, 2), c(0, 1, 1))
  add("PLAIN", 2L, NA, 200, 1L, 1L, 0L)
  con
}

test_that("run_join_samples lists joined samples with their note's first line and not-joined ones with the reason", {
  con <- join_db()
  j <- run_join_samples(con, 100, 500)
  expect_equal(j$joined$ID, c("JA", "JB"))
  expect_equal(j$joined$note[1], "Joined 3 contigs in this order: 1 (reversed), 2, 3.")
  expect_match(j$joined$note[2], "contigs were joined into a scaffold")
  expect_equal(j$left$ID, "DEC")
  expect_match(j$left$note, "match different GenBank references")
  expect_equal(nrow(run_join_samples(NULL, 100, 500)$joined), 0L)
  expect_equal(nrow(run_join_samples(con, NA, 500)$joined), 0L)
})

test_that("a crashed join reads join_notes in the failed samples", {
  con <- join_db()
  expect_match(run_failed_samples(con, "assemble", 100, 500)$note, "no outcome file")
  DBI::dbExecute(con, "INSERT INTO assemble VALUES
    ('CRASH', 3, '[blast] BLAST produced no output.', 'Not joined: this sample has no GenBank reference.', 200)")
  f <- run_failed_samples(con, "assemble", 100, 500)
  expect_equal(f$note[f$ID == "CRASH"], "[blast] BLAST produced no output.")
})

test_that("run report has Joined and Not joined sections only when needed", {
  d <- local_runs_project(c(assemble_2026 = "clean"))
  log <- file.path(run_dir(d, "nextflow"), "assemble_2026.nextflow.log")
  start <- as.numeric(nf_log_facts(log)$started)
  expect_false(grepl("Joined", run_report(d, log)$text))
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  DBI::dbExecute(con, "CREATE TABLE assemble (ID TEXT, assemble_switch INT, assemble_notes TEXT,
    join_notes TEXT, time_stamp INT)")
  DBI::dbExecute(con, "CREATE TABLE assemblies (ID TEXT, path INT, scaffold INT, ignore INT)")
  DBI::dbExecute(con, "INSERT INTO assemble VALUES ('JA', 2, NULL, 'Joined 2 contigs in this order: 1, 2.', ?)",
    params = list(start + 2))
  DBI::dbExecute(con, "INSERT INTO assemble VALUES ('DEC', 2, NULL, 'Not joined: reason.', ?)",
    params = list(start + 2))
  DBI::dbExecute(con, "INSERT INTO assemblies VALUES ('JA', 0, 0, 0), ('JA', 1, 1, 1), ('JA', 1, 2, 1),
    ('DEC', 1, 1, 0), ('DEC', 1, 2, 0)")
  DBI::dbDisconnect(con)
  r <- run_report(d, log)
  expect_match(r$text, "Joined into a scaffold (sample | note):\nJA | Joined 2 contigs in this order: 1, 2.", fixed = TRUE)
  expect_match(r$text, "Not joined (sample | reason):\nDEC | Not joined: reason.", fixed = TRUE)
  expect_equal(r$meta$result, "finished")
})

test_that("run_noref_samples lists Successful samples of the run that have no GenBank reference", {
  con <- join_db()
  DBI::dbExecute(con, "INSERT INTO assemble VALUES
    ('NH', 2, 'Assembly is in 3 contigs.; [blast] No GenBank reference: BLAST found no match in GenBank for any of this sample''s contigs. Without a reference, more.', NULL, 200),
    ('DL', 2, '[ref] No GenBank reference: BLAST matched MN123456.1, but its sequence could not be downloaded from NCBI. More.', NULL, 200),
    ('CR', 3, '[blast] BLAST produced no output. More.', NULL, 200),
    ('OLDNH', 2, '[blast] No GenBank reference: BLAST found no match. More.', NULL, 50)")
  n <- run_noref_samples(con, 100, 500)
  expect_equal(n$ID, c("DL", "NH"))
  expect_equal(n$note, c("BLAST matched MN123456.1, but its sequence could not be downloaded from NCBI.",
                         "BLAST found no match in GenBank for any of this sample's contigs."))
  expect_equal(nrow(run_noref_samples(con, NA, 500)), 0L)
  expect_equal(nrow(run_noref_samples(NULL, 100, 500)), 0L)
})

test_that("run report has a No GenBank reference section only when needed", {
  d <- local_runs_project(c(assemble_2026 = "clean"))
  log <- file.path(run_dir(d, "nextflow"), "assemble_2026.nextflow.log")
  start <- as.numeric(nf_log_facts(log)$started)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  DBI::dbExecute(con, "CREATE TABLE assemble (ID TEXT, assemble_switch INT, assemble_notes TEXT,
    join_notes TEXT, time_stamp INT)")
  DBI::dbExecute(con, "CREATE TABLE assemblies (ID TEXT, path INT, scaffold INT, ignore INT)")
  DBI::dbExecute(con, "INSERT INTO assemble VALUES ('OK', 2, 'Assembly is in 3 contigs.', NULL, ?)",
    params = list(start + 2))
  expect_false(grepl("No GenBank reference", run_report(d, log, con = con)$text))
  DBI::dbExecute(con, "INSERT INTO assemble VALUES ('NH', 2, '[blast] No GenBank reference: BLAST found no match in GenBank for any of this sample''s contigs. More.', NULL, ?)",
    params = list(start + 2))
  r <- run_report(d, log, con = con)
  DBI::dbDisconnect(con)
  expect_match(r$text, "\nNo GenBank reference (sample | reason):\nNH | BLAST found no match in GenBank for any of this sample's contigs.", fixed = TRUE)
  expect_equal(r$meta$result, "finished")
})

test_that("an assemble write clears a stale join note; a later join note stays", {
  for (f in c("assemble_workflow.nf", "coverage_userAsmb_workflow.nf")) {
    w <- nf_sql(f, "sqlWriteAssemble")
    expect_match(w, "UPDATE assemble SET", fixed = TRUE)
    con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
    DBI::dbExecute(con, "CREATE TABLE assemble (ID TEXT, paths INT, scaffolds INT, length INT, topology TEXT,
      assemble_switch INT, assemble_notes TEXT, time_stamp INT, poor_blast_ref TEXT, join_notes TEXT)")
    DBI::dbExecute(con, "INSERT INTO assemble (ID, assemble_switch, join_notes) VALUES ('A', 1, 'Old join note.'), ('B', 4, 'Old join note.')")
    DBI::dbExecute(con, w, params = list(NA, NA, NA, NA, 3L, "Insufficient sequencing depth", 100L, "A"))
    DBI::dbExecute(con, w, params = list(1L, 3L, 9000L, "linear", 4L, "", 100L, "B"))
    r <- DBI::dbGetQuery(con, "SELECT * FROM assemble ORDER BY ID")
    expect_true(all(is.na(r$join_notes)))
    expect_equal(r$assemble_notes[1], "Insufficient sequencing depth")
    DBI::dbExecute(con, "UPDATE assemble SET join_notes = 'New.' WHERE ID = 'B'")
    expect_equal(DBI::dbGetQuery(con, "SELECT join_notes FROM assemble WHERE ID = 'B'")[[1]], "New.")
    DBI::dbDisconnect(con)
  }
})

test_that("a declined sample whose note starts with a blank line is still listed", {
  con <- join_db()
  DBI::dbExecute(con, "UPDATE assemble SET join_notes = '\nNot joined: reason' WHERE ID = 'DEC'")
  expect_equal(run_join_samples(con, 100, 500)$left$note, "Not joined: reason")
})

# The clean fixture log with the end-of-run line of a Search GenBank again run
search_log <- function(d, line = "Searched GenBank again: S1, S2, S3") {
  log <- file.path(run_dir(d, "nextflow"), "assemble_2026.nextflow.log")
  x <- readLines(log)
  bye <- grep("Execution complete -- Goodbye", x)[1]
  stamp <- substr(x[bye], 1, 19)
  writeLines(append(x, paste0(stamp, " [main] INFO  nextflow.Nextflow - ", line), after = bye - 1L), log)
  log
}

search_db <- function(d, start) {
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  DBI::dbExecute(con, "CREATE TABLE assemble (ID TEXT, assemble_switch INT, assemble_notes TEXT,
    join_notes TEXT, time_stamp INT, blast_accession TEXT, blast_species TEXT, poor_blast_ref TEXT, blast_lineage TEXT)")
  DBI::dbExecute(con, "CREATE TABLE assemblies (ID TEXT, path INT, scaffold INT, ignore INT)")
  DBI::dbExecute(con, "INSERT INTO assemble VALUES
    ('S1', 2, NULL, NULL, ?, 'MN1', 'Danio rerio voucher USNM:FISH:1 mitochondrion, complete genome', 'good', NULL),
    ('S2', 2, '[blast] No GenBank reference: BLAST found no match in GenBank for any of this sample''s contigs. More.', NULL, ?, NULL, NULL, NULL, NULL),
    ('S3', 3, '[blast] BLAST produced no output. More.', NULL, ?, NULL, NULL, 'failed', NULL)",
    params = list(start + 2, start + 2, start + 2))
  con
}

test_that("nf_log_facts reads the samples searched again from the end-of-run line", {
  d <- local_runs_project(c(assemble_2026 = "clean"))
  expect_equal(nf_log_facts(file.path(run_dir(d, "nextflow"), "assemble_2026.nextflow.log"))$searched,
               character(0))
  expect_equal(nf_log_facts(search_log(d))$searched, c("S1", "S2", "S3"))
})

test_that("run_search_samples gives each searched sample's result", {
  d <- withr::local_tempdir()
  con <- search_db(d, 100)
  withr::defer(DBI::dbDisconnect(con))
  s <- run_search_samples(con, c("S1", "S2", "S3"))
  expect_equal(s$ID, c("S1", "S2", "S3"))
  expect_equal(s$note, c("GenBank reference MN1 (Danio rerio)", "no GenBank reference", "Failed; see Failed samples"))
  expect_equal(nrow(run_search_samples(con, character(0))), 0L)
  expect_equal(nrow(run_search_samples(NULL, "S1")), 0L)
})

test_that("a searched sample whose reference download failed is reported as in No GenBank reference", {
  d <- withr::local_tempdir()
  con <- search_db(d, 100)
  withr::defer(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "UPDATE assemble SET assemble_switch = 4 WHERE ID = 'S1'")
  DBI::dbExecute(con, nf_sql("blast_ref_fetch_workflow.nf", "sqlWriteBlastRefFetchFailed"),
                 params = list(nf_sql("blast_ref_fetch_workflow.nf", "refFetchFailedMsg"), "MN1", "S1"))
  why <- "BLAST matched MN1, but its sequence could not be downloaded from NCBI."
  expect_equal(run_search_samples(con, "S1")$note, paste("no GenBank reference:", why))
  n <- run_noref_samples(con, 100, 500)
  expect_equal(n$note[n$ID == "S1"], why)
  expect_equal(DBI::dbGetQuery(con, "SELECT blast_accession FROM assemble WHERE ID = 'S1'")[[1]], "MN1")
})

test_that("gb_species shortens a GenBank title to the species", {
  expect_equal(
    gb_species(c("Xyrichtys novacula voucher USNM:FISH:454742 mitochondrion, complete genome",
                 "Meles leucurus amurensis isolate Meles_leucurus_KOR001 mitochondrion, complete genome",
                 "Ovis orientalis breed Asian mouflon mitochondrion, complete genome",
                 "Danio rerio", NA)),
    c("Xyrichtys novacula", "Meles leucurus amurensis", "Ovis orientalis", "Danio rerio", NA))
})

test_that("run report has a Searched GenBank again section only when the log names samples", {
  d <- local_runs_project(c(assemble_2026 = "clean"))
  log <- file.path(run_dir(d, "nextflow"), "assemble_2026.nextflow.log")
  start <- as.numeric(nf_log_facts(log)$started)
  con <- search_db(d, start)
  withr::defer(DBI::dbDisconnect(con))
  expect_false(grepl("Searched GenBank again", run_report(d, log, con = con)$text, fixed = TRUE))
  r <- run_report(d, search_log(d, "Searched GenBank again: S1, S2"), con = con)
  expect_match(r$text, paste0("\nSearched GenBank again (sample | result):\n",
                              "S1 | GenBank reference MN1 (Danio rerio)\nS2 | no GenBank reference"), fixed = TRUE)
  expect_match(r$text, "No GenBank reference (sample | reason):\nS2 |", fixed = TRUE)
})

test_that("a join-only redo stamped with the run's time and joined is listed under Joined into a scaffold", {
  d <- local_runs_project(c(assemble_2026 = "clean"))
  log <- file.path(run_dir(d, "nextflow"), "assemble_2026.nextflow.log")
  start <- as.numeric(nf_log_facts(log)$started)
  con <- DBI::dbConnect(RSQLite::SQLite(), file.path(d, ".sqlite"))
  withr::defer(DBI::dbDisconnect(con))
  DBI::dbExecute(con, "CREATE TABLE assemble (ID TEXT, assemble_switch INT, assemble_notes TEXT,
    join_notes TEXT, time_stamp INT)")
  DBI::dbExecute(con, "CREATE TABLE assemblies (ID TEXT, path INT, scaffold INT, ignore INT)")
  DBI::dbExecute(con, "INSERT INTO assemble VALUES ('REDO', 2, NULL, 'Joined 2 contigs in this order: 1, 2.', 50)")
  DBI::dbExecute(con, "INSERT INTO assemblies VALUES ('REDO', 0, 0, 0), ('REDO', 1, 1, 1), ('REDO', 1, 2, 1)")
  DBI::dbExecute(con, nf_sql("blast_redo_workflow.nf", "sqlRedoStamp"), params = list(start + 2, "REDO"))
  expect_match(run_report(d, log, con = con)$text,
               "Joined into a scaffold (sample | note):\nREDO | Joined 2 contigs in this order: 1, 2.", fixed = TRUE)
})
