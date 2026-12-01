# MitoPilot CLI Mode, Stage 3 (`mitopilot review`, focused app launch, `mitopilot app`) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Parked samples are cleared from the terminal: `mitopilot review` walks through them one by one and, when eyes are needed, opens the app already focused on that sample; `mitopilot app` opens the whole app; `mitopilot export` can hand a flagged group to the app's outlier review and carry on afterwards.

**Architecture:** The command line starts the existing Shiny app in its own process, in the foreground, and waits for it to stop (the app already stops when the last browser window closes). What the app should focus on and which buttons are off travel in one R option, `MitoPilot.launch`, read once per session; with the option unset the app is exactly as today. The walk-through and the export prompt reuse the stage 1 and 2 shared core for every terminal-only decision.

**Tech Stack:** R (>= 4.4), shiny, shinyjs, reactable 0.4.x JavaScript API (`Reactable.setFilter`), DBI/RSQLite, testthat, chromote (browser checks).

**Spec:** `tools/cli_mode_design.md` (sections "Command surface", "Export", "Review walk-through", "Testing", "Build order" item 3). Earlier plans for conventions: `tools/cli_mode_stage1_plan.md`, `tools/cli_mode_stage2_plan.md`. Browser harness notes: `dev/cli_mode/README.md`, `dev/ui_review/HARNESS_README.md` (both git-ignored).

## Global Constraints

- No new package dependencies. No non-ASCII characters in code. Minimal comments.
- `MitoPilot()` started the normal way must not change: with `getOption("MitoPilot.launch")` NULL no new code path writes, disables, filters, or opens anything. Every task that edits an `app_*.R` file reruns the browser click-through groups named in that task on the branch and on the task's base commit and compares database rows (protocol in `dev/cli_mode/README.md`).
- Rules live once, in the shared core. The walk-through calls `override_accept()`, `set_unit_state()`, `cli_opts_assign()`, `project_status()`; it never re-implements a lock, a quality check, or a requeue.
- A command-line launch switches off Update and (focused review only) Export Data, and nothing else. Focus is a starting point: the user can close the details window, clear the filter, change tabs, open other samples, and open and save every settings window, exactly as in a normal launch. No task may add another restriction.
- The app is never opened while a pipeline run is active on the project (`run_active()`); the message is the existing "A run is still in progress in this project: NAME".
- The command line writes nothing to the database while the app it started is open. Its own connection stays open and idle (an idle SQLite connection holds no lock); it re-reads after the app stops.
- Exit codes: 0 done and nothing parked; 1 error or refused; 2 finished but samples are still parked (or export not done).
- `review` needs a terminal (`cli_is_interactive()`); without one it stops with exit 1 and names `mitopilot accept --override`, `hold`, and `requeue`.
- User-facing words: "quality checks", `failed_checks`, "settings set", "accepted", "parked", "on hold". Never show R function names in terminal or app text.
- Browser checks must start the app through the installed `mitopilot` command (an `Rscript` process, where `interactive()` is FALSE), not from an R console.
- Work on branch `cli-mode`. Commit per task, brief messages, no attribution lines, never push.
- NEWS.md entries go under `# MitoPilot (development version)`.

## Review Focus

1. The focused sample cannot be shown as asked (its assembly never produced output, so it has no details window; the unit is fragmented; the sample was removed or ignored since the list was built): the app still opens on the right tab with the table filtered, shows one plain notice, and never errors or opens another sample.
2. The user never opens the link, or presses Ctrl-C in the terminal while the app is waiting (common on a remote session): the command stops the app cleanly, says so, and returns to the walk-through menu for the same sample instead of dying with a stack trace or leaving the port held.
3. The requested port is taken, or `--port` is not a whole number from 1024 to 65535: refused before anything opens, with the reason; nothing half-started.
4. A page reload, or a second browser tab on the same link, during a focused launch: focus is applied again in the new tab, the app does not stop until the last tab closes, and the command does not move on early.
5. A restricted action reached without the button (keyboard shortcut for Update, a stale browser tab, a typed-in input value): refused on the server with the same notice; no run starts and no export files are written from a focused launch.

---

## File Structure

| File | Responsibility |
|---|---|
| `R/app_launch.R` (new) | `app_launch()`, `launch_blocks()`, `launch_apply()`, `launch_filter_table()`: everything the app knows about a command-line launch |
| `R/cli_app.R` (new) | `cli_free_port()`, `cli_app_endpoint()`, `cli_run_app()`, `cli_cmd_app()` |
| `R/cli_review.R` (new) | `cli_cmd_review()` and its helpers |
| `R/cli_commands.R` | "review in app" choice in `cli_export()`; `--host`, `--port`, `--no-browser` on `export` and `auto` |
| `R/cli_main.R` | usage text lists `review` and `app` |
| `R/app_server.R`, `R/app_server_userAsmb.R` | read the launch, switch tab, apply restrictions |
| `R/app_assemble.R`, `R/app_assemble_userAsmb.R`, `R/app_annotate.R` | focus: filter the table, open the details window |
| `R/app_export.R` | focus: open the outlier review for a group; no file writing in a focused launch |
| `tests/testthat/test-app-launch.R`, `test-cli-app.R`, `test-cli-review.R`, `test-cli-export.R` | tests |
| `dev/cli_mode/actions_s3_*.R`, `dev/cli_mode/e2e_s3.sh` (git-ignored) | browser checks and the end-to-end script |
| `vignettes/Command-Line.Rmd`, `NEWS.md` | docs |

The launch value, used throughout (a plain list held in `options(MitoPilot.launch = )`):

```r
list(
  mode  = "review" | "app",      # "review": focused launch; "app": mitopilot app
  focus = NULL |
          list(stage = "assemble", ID = "S1") |
          list(stage = "annotate", ID = "S1", path = 1L, scaffold = 1L) |
          list(stage = "export", group = "g1")
)
```

Restrictions by mode (spec table "App behaviour when started from the command line"): Update is off in both modes; the toolbar "Export Data" button is off in `"review"` only. Everything else stays open.

---

### Task 1: Launch plumbing, button restrictions, `mitopilot app`

**Files:** Create `R/app_launch.R`, `R/cli_app.R`, `tests/testthat/test-app-launch.R`, `tests/testthat/test-cli-app.R`, `dev/cli_mode/actions_s3_restrict.R`. Modify `R/app_server.R` (Update relay near line 180, Export relay near line 203), `R/app_server_userAsmb.R` (same relays), `R/cli_main.R` (`cli_usage`).

**Interfaces, produces:**
- `app_launch()` -> the launch list or NULL. Reads `getOption("MitoPilot.launch")`; anything that is not a list with `mode` in `c("review", "app")` is NULL.
- `launch_blocks(launch, what)` -> TRUE/FALSE, pure. `what` is `"run"` or `"export"`. `"run"` is blocked whenever `launch` is not NULL; `"export"` only when `launch$mode == "review"`.
- `launch_notice(what)` -> the notice text. Exact copy: run: `"Started from the command line. Run workflows with 'mitopilot run' after closing this window."`; export: `"Started from the command line for review. Export continues in the terminal after closing this window."`
- `launch_apply(session, launch)`: called once per session from both servers. Greys out the blocked toolbar buttons and sets their hover text to the notice. Both Update buttons share the id `run_modal`, so disable by selector (`shinyjs::disable(selector = "button#run_modal")`), not by id; Export Data is `button#export`.
- Server guard: in both servers, the `input$run_modal` and `input$export` relays show the notice as a toast (`mp_toast(..., type = "warning")`) and do not `trigger()` when `launch_blocks()` is TRUE. `session$userData$launch <- app_launch()` is set before the modules start.
- `cli_free_port()` -> integer, a free port from 3000 to 8000 found with base `serverSocket()` (no `httpuv` import).
- `cli_app_endpoint(opts)` -> `list(host, port, browser)` from parsed options `host`, `port`, `browser`. Remote session when any of: `SSH_CONNECTION` or `SSH_TTY` set; Linux with neither `DISPLAY` nor `WAYLAND_DISPLAY`; `is_hydra_cluster()`; `is_sedna_cluster()`. Remote default: `host = "0.0.0.0"`, `browser = FALSE`. Desktop default: `host = "127.0.0.1"`, `browser = TRUE`. `--host`, `--port`, `--no-browser` override. `port` defaults to `cli_free_port()`. A given port must be a whole number 1024 to 65535 and free, else `cli_fail()` naming the port.
- `cli_run_app(path, launch, endpoint)` -> invisible TRUE when the app stopped normally, FALSE when interrupted. Refuses on `run_active(path)`. Runs with the working directory set to `path` (the app reads `.config` from the working directory) and `MitoPilot.launch`, `MitoPilot.db` set for the duration only: `shiny::runApp(run_app(host = , port = , launch.browser = ))`. `run_app()` already prints the tunnel command and link when the browser is off. Prints before starting: `"Opening the app. Close the browser tab when you are done; this command continues afterwards."` An interrupt is caught, reported as `"App stopped."`, and returns FALSE.
- `cli_cmd_app(args)`: options `--project`, `--host`, `--port`, `--no-browser`; `cli_run_app(path, list(mode = "app", focus = NULL), endpoint)`; returns 0.
- `CLI_DESC_APP <- c(host = ..., port = ..., browser = ...)` shared option help for `app`, `review`, `export`, `auto` (parse with `flags = "browser"` so `--no-browser` is accepted).

- [ ] **Step 1: Failing tests, `test-app-launch.R`**

```r
test_that("no launch option means no restrictions", {
  withr::local_options(MitoPilot.launch = NULL)
  expect_null(app_launch())
  expect_false(launch_blocks(NULL, "run")); expect_false(launch_blocks(NULL, "export"))
})
test_that("review mode blocks run and export, app mode only run", {
  r <- list(mode = "review", focus = list(stage = "assemble", ID = "A")); a <- list(mode = "app", focus = NULL)
  expect_true(launch_blocks(r, "run")); expect_true(launch_blocks(r, "export"))
  expect_true(launch_blocks(a, "run")); expect_false(launch_blocks(a, "export"))
})
test_that("a malformed option is ignored", {
  withr::local_options(MitoPilot.launch = "review"); expect_null(app_launch())
  withr::local_options(MitoPilot.launch = list(mode = "other")); expect_null(app_launch())
})
```

- [ ] **Step 2: Failing tests, `test-cli-app.R`**

```r
test_that("endpoint: desktop opens a browser on loopback", {
  withr::local_envvar(SSH_CONNECTION = NA, SSH_TTY = NA, DISPLAY = ":0")
  local_mocked_bindings(is_hydra_cluster = function() FALSE, is_sedna_cluster = function() FALSE)
  e <- cli_app_endpoint(list())
  expect_equal(e$host, "127.0.0.1"); expect_true(e$browser); expect_true(e$port >= 3000 && e$port <= 8000)
})
test_that("endpoint: SSH session binds for a tunnel, no browser", {
  withr::local_envvar(SSH_CONNECTION = "1.2.3.4 1 5.6.7.8 22")
  e <- cli_app_endpoint(list())
  expect_equal(e$host, "0.0.0.0"); expect_false(e$browser)
})
test_that("endpoint: flags override, bad or busy port refused", {
  withr::local_envvar(SSH_CONNECTION = "x")
  e <- cli_app_endpoint(list(host = "127.0.0.1", port = "4999", browser = FALSE))
  expect_equal(e$port, 4999L); expect_equal(e$host, "127.0.0.1")
  expect_error(cli_app_endpoint(list(port = "80")), "1024")
  expect_error(cli_app_endpoint(list(port = "abc")), "port")
  s <- serverSocket(4998); withr::defer(close(s))
  expect_error(cli_app_endpoint(list(port = "4998")), "4998")
})
test_that("cli_run_app refuses during a run and sets options only while running", {
  f <- local_project_fixture("A")
  seen <- NULL
  local_mocked_bindings(
    run_app = function(...) "app",
    cli_shiny_run = function(app) { seen <<- list(launch = getOption("MitoPilot.launch"), wd = getwd()); invisible() }
  )
  l <- list(mode = "app", focus = NULL)
  expect_true(cli_run_app(f$path, l, list(host = "127.0.0.1", port = 4997L, browser = FALSE)))
  expect_equal(seen$launch, l); expect_equal(normalizePath(seen$wd), normalizePath(f$path))
  expect_null(getOption("MitoPilot.launch"))
  local_mocked_bindings(run_active = function(path) "run_x")
  expect_error(cli_run_app(f$path, l, list(host = "127.0.0.1", port = 4997L, browser = FALSE)), "still in progress")
})
test_that("app command parses --no-browser and returns 0", {
  f <- local_project_fixture("A"); got <- NULL
  local_mocked_bindings(cli_run_app = function(path, launch, endpoint) { got <<- list(launch, endpoint); TRUE })
  expect_equal(cli_main(c("app", "--project", f$path, "--no-browser", "--port", "4996")), 0L)
  expect_equal(got[[1]]$mode, "app"); expect_false(got[[2]]$browser); expect_equal(got[[2]]$port, 4996L)
})
```

(`cli_shiny_run <- function(app) shiny::runApp(app)` is a one-line internal wrapper in `R/cli_app.R`, there so tests can replace it.)

- [ ] **Step 3:** Run `Rscript -e 'devtools::test(filter = "app-launch|cli-app")'`. Expected: FAIL, functions not found.
- [ ] **Step 4:** Implement `R/app_launch.R` and `R/cli_app.R` to the interfaces above; add `review` and `app` to the command list in `cli_usage()`.
- [ ] **Step 5:** Wire the two servers: set `session$userData$launch`, call `launch_apply()`, guard the two relays. With `app_launch()` NULL none of this code may run a shinyjs call or change a relay.
- [ ] **Step 6:** Run the tests again. Expected: PASS. Run the whole suite: 0 failures.
- [ ] **Step 7: Browser check `dev/cli_mode/actions_s3_restrict.R`** on scratch copies of a read-based project and a user-assembly project (make them as `dev/cli_mode/prep_t12.sh` does). Start with `mitopilot app --no-browser --port P`, then with chromote assert, on Assemble and Annotate tabs: both Update buttons disabled with the notice as hover text; `Shiny.setInputValue('run_modal', 1, {priority: 'event'})` opens no run window and shows the notice; Export Data enabled and its window opens. Start again with `MitoPilot.launch` mode `"review"` (through `MitoPilot:::cli_run_app` from `Rscript`): Export Data disabled, `Shiny.setInputValue('export', 1, {priority: 'event'})` opens no window. Close the page: the command returns within about 10 seconds with exit 0.
- [ ] **Step 8: App regression.** Group `g14` of `dev/cli_mode/app_regression.R` on the branch and on the base commit: all actions identical.
- [ ] **Step 9:** Commit `cli: mitopilot app, command-line launch restrictions`.

---

### Task 2: Focused launch on Assemble and Annotate

**Files:** Modify `R/app_launch.R`, `R/app_server.R`, `R/app_server_userAsmb.R`, `R/app_assemble.R`, `R/app_assemble_userAsmb.R`, `R/app_annotate.R`, `tests/testthat/test-app-launch.R`. Create `dev/cli_mode/actions_s3_focus.R`.

**Interfaces:**
- Consumes: `app_launch()`, `session$userData$launch`, `cli_run_app()` (Task 1).
- Produces:
  - `launch_tab(launch)` -> `"Assemble"`, `"Annotate"`, `"Export"`, or NULL (no focus). Pure.
  - `launch_focus_row(data, focus)` -> the one matching row of a module's table data (`ID` for assemble; `ID`, `path`, `scaffold` for annotate), or a zero-row frame. Pure.
  - `launch_filter_table(table_id, value, session)`: puts `value` in the table's `ID` column filter box with the reactable JavaScript API (`Reactable.setFilter(table_id, "ID", value)`), retrying until the table exists (give up quietly after 10 seconds). The filter is the ordinary column filter, so the user clears it by emptying the box. It is a contains-match: other samples whose ID contains the value stay visible; that is accepted.
  - Server: when `launch_tab()` is not NULL, both servers select that tab with `shinyWidgets::updateRadioGroupButtons(session, "mode", selected = )` after the modules start.
  - Each of the three table modules gets one observer that fires once per session, the first time its table data is loaded with a focus for its stage: filter the table; then open the details window by setting `rv$updating` to the focused row and triggering the module's existing flag (`"coverage_modal"` for both Assemble modules, `"annotations_modal"` for Annotate, with `session$userData$in_outlier_review <- FALSE`). Do not use the `goto_annotate` flag: it marks the window as part of an outlier review.
  - No details window exists for the row (Assemble: `assemble_switch` not above 1; Annotate: `topology == "fragmented"`), or no row matches: keep the tab and filter, show one `mp_toast()` instead. Exact copy: no window: `"<ID> has no details window yet. Use the table to change its state or settings."`; no row: `"<ID> is not in this table. Clear the ID filter to see all samples."`

- [ ] **Step 1: Failing tests** added to `test-app-launch.R`

```r
test_that("launch_tab maps the focus stage", {
  expect_null(launch_tab(NULL)); expect_null(launch_tab(list(mode = "app", focus = NULL)))
  expect_equal(launch_tab(list(mode = "review", focus = list(stage = "assemble", ID = "A"))), "Assemble")
  expect_equal(launch_tab(list(mode = "review", focus = list(stage = "annotate", ID = "A", path = 1L, scaffold = 1L))), "Annotate")
  expect_equal(launch_tab(list(mode = "review", focus = list(stage = "export", group = "g"))), "Export")
})
test_that("launch_focus_row finds one unit or nothing", {
  d <- data.frame(ID = c("A", "A", "B"), path = c(1, 2, 1), scaffold = c(1, 1, 1))
  expect_equal(nrow(launch_focus_row(d, list(stage = "annotate", ID = "A", path = 2L, scaffold = 1L))), 1L)
  expect_equal(nrow(launch_focus_row(d, list(stage = "annotate", ID = "C", path = 1L, scaffold = 1L))), 0L)
  expect_equal(launch_focus_row(data.frame(ID = c("A", "B")), list(stage = "assemble", ID = "B"))$ID, "B")
})
```

- [ ] **Step 2:** Run `devtools::test(filter = "app-launch")`. Expected: FAIL.
- [ ] **Step 3:** Implement the helpers and the three module observers and the tab switch.
- [ ] **Step 4:** Run the tests. Expected: PASS; whole suite 0 failures.
- [ ] **Step 5: Browser check `dev/cli_mode/actions_s3_focus.R`**, app started from `Rscript` through `MitoPilot:::cli_run_app()` with a `"review"` launch, on scratch copies of a read-based project, a user-assembly project, and a user-annotation project. For each case assert the active tab, the value in the `ID` filter box, the number of visible rows, and the open window's title:
  1. assemble focus, finished sample: Assemble tab, filtered, coverage details window open for that sample.
  2. assemble focus, failed sample (no output): filtered, no window, the "no details window yet" notice.
  3. annotate focus on a sample with two paths, second path named: Annotate tab, filtered, details window open on that path (check the unit shown), and the window carries no "Back to Review" control.
  4. annotate focus on a unit that does not exist: the "not in this table" notice, no window, no error in the R log.
  5. Reload the page in case 1: focus is applied again; opening a second tab then closing the first does not stop the app; closing the last one does.
  6. Clear the filter box: all rows return; lock the sample in the window: the database row changes exactly as in a normal launch (compare with the same click in a normal launch on a second copy).
  7. Free movement and settings: in case 1 close the details window, clear the filter, select a different sample, open its assemble settings window, save a changed value to a new settings set; switch to the Annotate tab and save a changed annotate settings set for one unit. Each save writes the same rows as the same clicks in a normal launch (second copy), and the samples are queued to run again.
- [ ] **Step 6: App regression.** Groups `g14` and `g6` on the branch and on the Task 1 commit: all actions identical.
- [ ] **Step 7:** Commit `app: focused launch on one sample from the command line`.

---

### Task 3: `mitopilot review` walk-through

**Files:** Create `R/cli_review.R`, `tests/testthat/test-cli-review.R`. Modify `R/cli_commands.R` only if a helper there needs exporting to the new file (no behaviour change).

**Interfaces:**
- Consumes: `cli_run_app(path, launch, endpoint)`, `cli_app_endpoint(opts)`, `CLI_DESC_APP` (Task 1); from stages 1 and 2: `project_status(con, dir_out)`, `override_accept(con, dir_out, stage, units, reason)`, `set_unit_state(con, stage, units, state)`, `cli_opts_assign(proj, stage, name, units, yes)`, `opts_stages(project_type)`, `opts_project_type(proj)`, `list_opts_sets(con, stage, project_type)`, `cli_ask()`, `cli_readline()`, `cli_resolve_units()`, `cli_unit_label()`, `run_active()`.
- Produces:
  - `cli_cmd_review(args)`: options `--project`, `--stage assemble|annotate`, `--samples A,B` (sample IDs or `ID:path:scaffold`), `--host`, `--port`, `--no-browser`. Returns 0 or 2.
  - `cli_review_todo(con, dir_out, stage = NULL, units = NULL)` -> data.frame `ID, path, scaffold, stage, failed_checks`, parked units only (`!locked & nzchar(failed_checks)`), one row per sample at the assemble stage and one per unit at the annotate stage, ordered assemble before annotate, then `ID`, `path`, `scaffold`. `units` (from `cli_resolve_units`) narrows it.
  - `cli_review_choices(u)` -> named character vector for `cli_ask()`, in this order, with these rules. `u` is one row of the todo.

    | name | label | offered |
    |---|---|---|
    | `open` | `open in app` | always |
    | `requeue` | `run again (same or different settings)` | always |
    | `accept` | `accept anyway (logged as an override)` | not when `failed_checks` contains `failed`, `on_hold`, or `output_missing` |
    | `hold` | `put on hold` | not when `failed_checks` contains `on_hold` |
    | `skip` | `skip` | always |
    | `quit` | `quit` | always |

  - `cli_review_change(before, after, u)` -> character vector of lines, pure; `before` and `after` are `project_status()` frames. First line is about `u`: `"<label>: accepted"`, `"<label>: still parked (<failed_checks>)"`, `"<label>: queued to run again"`, or `"<label>: no longer in the project"`; when the unit moved on a stage, `"<label>: accepted at assemble; annotate: <state or failed_checks>"`. Then, when other units started waiting during the app session, `"<n> other unit(s) queued to run again"`.

**Behaviour of the loop:**
- Refuse without a terminal; refuse while a run is active.
- `--samples` naming an unknown sample is an error; naming one that is not parked prints `"Not parked: <names>"` and continues with the rest.
- Nothing parked: print `"Nothing parked"`, return 0.
- Compute the endpoint once, before the first prompt, so one port and one tunnel last the whole walk-through.
- Loop: recompute the todo after every decision; take the first unit not yet visited in this run; stop when none is left. Visited means the user chose skip, hold, accept, requeue, or came back from the app. (Recomputing picks up units that became parked because of a choice made in the app.)
- Per unit print `"[i of n] <label>  stage: <stage>  failed quality checks: <failed_checks>"`, then the menu.
- `open`: `cli_run_app()` with `list(mode = "review", focus = <unit>)`; afterwards print `cli_review_change()`; the unit counts as visited. If `cli_run_app()` returned FALSE (interrupted), show the same unit's menu again.
- `accept`: ask `"Reason (optional): "`; `override_accept()`; if it reports the unit as blocked, print `"Could not accept: <reason>"` and show the menu again.
- `hold`: `set_unit_state(..., 0)`.
- `requeue`: second menu `same settings` / one entry per settings stage that applies to the unit (`opts_stages()` rows whose `switch_stage` equals the unit's stage) / `back`. Same settings: `set_unit_state(..., 1)`. A stage: third menu of that stage's other sets plus `back`; choosing one calls `cli_opts_assign(proj, stage, set, units, yes = TRUE)`. No other set exists: print `"Only one <stage> settings set exists. Create another with: mitopilot opts set <stage> NAME --key value"` and return to the unit's menu.
- `quit` ends the loop.
- End: print counts of accepted, queued, on hold, skipped, and how many are still parked; when units are waiting, print `"Run them with: mitopilot run assemble"` and/or `annotate`. Return 2 if anything is still parked, else 0.

- [ ] **Step 1: Failing tests, `test-cli-review.R`** (answers fed with `textConnection()` through `MitoPilot.cli_input`, `MitoPilot.cli_interactive = TRUE`, as `test-cli-main.R` does; `cli_run_app` and `cli_app_endpoint` mocked)

```r
rev_run <- function(f, answers, ...) {
  con <- textConnection(answers); withr::defer(close(con))
  withr::local_options(MitoPilot.cli_interactive = TRUE, MitoPilot.cli_input = con)
  suppressMessages(cli_cmd_review(c("--project", f$path, ...)))
}
test_that("review needs a terminal", {
  f <- local_project_fixture("A", assembled = TRUE, topology = "linear")
  withr::local_options(MitoPilot.cli_interactive = FALSE)
  expect_equal(cli_main(c("review", "--project", f$path)), 1L)
})
test_that("nothing parked returns 0", {
  f <- local_project_fixture("A", assembled = TRUE, on_disk = "A")   # circular, deep: passes
  expect_equal(rev_run(f, character()), 0L)
})
test_that("choices follow the failed checks", {
  expect_false("accept" %in% names(cli_review_choices(data.frame(stage = "assemble", failed_checks = "failed,linear"))))
  expect_false("hold" %in% names(cli_review_choices(data.frame(stage = "assemble", failed_checks = "on_hold"))))
  expect_equal(names(cli_review_choices(data.frame(stage = "annotate", failed_checks = "warnings"))),
               c("open", "requeue", "accept", "hold", "skip", "quit"))
})
test_that("accept anyway locks and logs an override with the reason", {
  f <- local_project_fixture("A", assembled = TRUE, topology = "linear", on_disk = "A")
  expect_equal(rev_run(f, c("3", "looked fine")), 0L)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_lock FROM assemble")[[1]], 1)
  lg <- DBI::dbGetQuery(f$con, "SELECT action, rules, reason FROM review_log")
  expect_equal(lg$action, "override"); expect_match(lg$rules, "linear"); expect_equal(lg$reason, "looked fine")
})
test_that("skip leaves it parked and returns 2; quit stops early", {
  f <- local_project_fixture(c("A", "B"), assembled = TRUE, topology = "linear", on_disk = c("A", "B"))
  before <- db_dump(f$con)
  expect_equal(rev_run(f, c("5", "6")), 2L)      # skip A, quit at B
  expect_equal(db_dump(f$con), before)
})
test_that("run again with same settings queues the unit", {
  f <- local_project_fixture("A", assembled = TRUE, topology = "linear", on_disk = "A")
  expect_equal(rev_run(f, c("2", "1")), 0L)
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_switch FROM assemble")[[1]], 1)
})
test_that("run again with a different settings set assigns it", {
  f <- local_project_fixture("A", assembled = TRUE, topology = "linear", on_disk = "A")
  opts(f, "set", "assemble", "big", "--memory", "64")
  st <- opts_stages("reads"); i <- which(st$stage[st$switch_stage %in% "assemble"] == "assemble")
  rev_run(f, c("2", as.character(i + 1L), "1"))   # run again; assemble settings; first other set
  expect_equal(DBI::dbGetQuery(f$con, "SELECT assemble_opts, assemble_switch FROM assemble")[1, ], data.frame(assemble_opts = "big", assemble_switch = 1), ignore_attr = TRUE)
})
test_that("only one set: told how to make another, back at the menu", {
  f <- local_project_fixture("A", assembled = TRUE, topology = "linear", on_disk = "A")
  expect_message(rev_run_loud(f, c("2", "2", "5")), "mitopilot opts set")   # run again; first settings stage; then skip
})
test_that("open in app passes the unit, reports the change, and writes nothing itself", {
  f <- local_project_fixture("A", annotated = TRUE, warnings = 2)
  got <- NULL
  local_mocked_bindings(
    cli_app_endpoint = function(opts) list(host = "127.0.0.1", port = 4990L, browser = FALSE),
    cli_run_app = function(path, launch, endpoint) {
      got <<- launch
      DBI::dbExecute(f$con, "UPDATE annotate SET annotate_lock = 1")   # the user locked it in the app
      TRUE
    })
  expect_equal(rev_run(f, "1"), 0L)
  expect_equal(got, list(mode = "review", focus = list(stage = "annotate", ID = "A", path = 1L, scaffold = 1L)))
})
test_that("interrupted app returns to the same unit", {
  f <- local_project_fixture("A", annotated = TRUE, warnings = 2); n <- 0
  local_mocked_bindings(cli_app_endpoint = function(opts) list(host = "x", port = 1L, browser = FALSE),
                        cli_run_app = function(...) { n <<- n + 1; FALSE })
  expect_equal(rev_run(f, c("1", "1", "5")), 2L); expect_equal(n, 2)
})
test_that("change report wording", {
  u <- data.frame(ID = "A", path = NA, scaffold = NA, stage = "assemble")
  b <- data.frame(ID = c("A", "B"), path = 1, scaffold = 1, stage = "assemble", locked = FALSE,
                  failed_checks = c("linear", ""), waiting = FALSE, state = "Success")
  a <- b; a$failed_checks[1] <- ""; a$waiting <- c(TRUE, TRUE)
  out <- cli_review_change(b, a, u)
  expect_match(out[1], "A: queued to run again"); expect_match(out[2], "1 other unit")
  expect_match(cli_review_change(b, b, u)[1], "still parked \\(linear\\)")
  expect_match(cli_review_change(b, b[2, ], u)[1], "no longer in the project")
})
test_that("--samples: unknown is an error, not parked is skipped; refused during a run", {
  f <- local_project_fixture(c("A", "B"), assembled = TRUE, topology = c("linear", "circular"), on_disk = c("A", "B"))
  expect_equal(cli_main(c("review", "--project", f$path, "--samples", "ZZ")), 1L)
  expect_equal(rev_run(f, character(), "--samples", "B"), 0L)
  local_mocked_bindings(run_active = function(path) "run_x")
  withr::local_options(MitoPilot.cli_interactive = TRUE)
  expect_equal(cli_main(c("review", "--project", f$path)), 1L)
})
```

(`rev_run_loud` is `rev_run` without `suppressMessages`. Menu numbers in the answers follow the table order above; adjust only if an entry is hidden for that fixture.)

- [ ] **Step 2:** Run `devtools::test(filter = "cli-review")`. Expected: FAIL, `cli_cmd_review` not found.
- [ ] **Step 3:** Implement `R/cli_review.R` to the interfaces and loop rules above.
- [ ] **Step 4:** Run the tests. Expected: PASS; whole suite 0 failures.
- [ ] **Step 5:** Commit `cli: review walk-through`.

---

### Task 4: Outlier review in the app from `mitopilot export`

**Files:** Modify `R/app_export.R` (`run_export` near line 1421, `present_review` near 1680, the review window footer near 2003, `review_done` observer near 2224), `R/cli_commands.R` (`CLI_FLAGGED_MENU`, `cli_cmd_export`, `cli_export`, `cli_cmd_auto`), `tests/testthat/test-cli-export.R`. Create `dev/cli_mode/actions_s3_export.R`.

**Interfaces:**
- Consumes: `cli_run_app()`, `cli_app_endpoint()`, `CLI_DESC_APP`, `launch_blocks()`, `session$userData$launch` (Tasks 1 and 2: the Export tab is already selected by `launch_tab()`).
- Produces, command line:
  - `CLI_FLAGGED_MENU` gains a first entry `review = "review in app"`. `--flagged` still accepts only `ask`, `stop`, `drop`, `keep`.
  - `cli_export(proj, group, choice, yes = FALSE, keep_confirmed = FALSE, endpoint = NULL)`. On `review`: `endpoint` is computed on first use and kept; `cli_run_app(proj$path, list(mode = "review", focus = list(stage = "export", group = group)), endpoint)`; then every check in `cli_export` runs again from the top with `choice = "ask"` (the group may have changed in the app), so the prompt repeats only if something is still flagged. A group left empty by the app session fails with the existing "has nothing to export" message.
  - `export` and `auto` accept `--host`, `--port`, `--no-browser` and pass them on.
- Produces, app:
  - In `export_server`, an observer that fires once per session, the first time the Export table data is loaded with `focus$stage == "export"`: sets `rv$review_group` and the three thresholds from the saved export settings (`get_export_opts(con)`: `start_aa`, `stop_aa`, `ident_pct`), leaves `rv$export_params` and `rv$export_done_path` NULL, and starts the same review `run_export()` starts. To share that code, move the body of `run_export()`'s `if (do_review)` branch into a local function `start_review(group, on_screen)` called from both places; `run_export()` must behave exactly as before.
  - The group is not in the project or has fewer than two records: one `mp_alert()`, no review. Exact copy: `"Export group '<group>' has nothing to compare. Close this window to return to the terminal."`
  - In a focused launch (`launch_blocks(launch, "export")` TRUE) nothing writes export files: `present_review()` with no flagged gene shows `mp_alert(title = "Nothing is flagged now", text = "Close this window to continue the export in the terminal.")` instead of calling `finalize_export()`; the review window's primary button is labelled `"Done reviewing"` and its observer closes the window and shows the same text as a toast instead of calling `finalize_export()`. "Stop without exporting" keeps its behaviour. The internal-stop warning and "Back to Review" after an edit work as in a normal launch.

- [ ] **Step 1: Failing tests** added to `test-cli-export.R` (existing fixtures there mock `export_flags` and `export_files`; follow that file's pattern)

```r
test_that("review in app is offered first and reruns the check afterwards", {
  f <- local_export_fixture(ids = c("A", "B"))
  n_flag <- 0; launched <- NULL; exported <- FALSE
  local_mocked_bindings(
    export_flags = function(project, group) {
      n_flag <<- n_flag + 1
      list(report = tempfile(), flagged = if (n_flag == 1) data.frame(ID = "A", gene = "cox1", why = "outlier")
           else data.frame(ID = character(), gene = character(), why = character()))
    },
    cli_app_endpoint = function(opts) list(host = "127.0.0.1", port = 4989L, browser = FALSE),
    cli_run_app = function(path, launch, endpoint) { launched <<- launch; TRUE },
    export_files = function(...) { exported <<- TRUE; invisible() })
  con <- textConnection("1"); withr::defer(close(con))
  withr::local_options(MitoPilot.cli_interactive = TRUE, MitoPilot.cli_input = con)
  expect_equal(names(CLI_FLAGGED_MENU)[1], "review")
  expect_equal(suppressMessages(cli_cmd_export(c("g1", "--project", f$path))), 0L)
  expect_equal(launched$focus, list(stage = "export", group = "g1"))
  expect_equal(n_flag, 2); expect_true(exported)
  expect_equal(nrow(DBI::dbGetQuery(f$con, "SELECT * FROM review_log")), 0L)
})
test_that("still flagged after the app: prompt repeats; cancel exports nothing", {
  # export_flags always returns A flagged; answers: 1 (review), then the cancel entry
  # expect exit 2, export_files not called, cli_run_app called once
})
test_that("--flagged review is not a scripted choice", {
  f <- local_export_fixture(ids = c("A", "B"))
  expect_equal(cli_main(c("export", "g1", "--project", f$path, "--flagged", "review")), 1L)
})
test_that("one endpoint for repeated reviews", {
  # export_flags flagged twice then clean; answers 1, 1; cli_app_endpoint called once
})
```

Write the two commented tests in full in the same style.

- [ ] **Step 2:** Run `devtools::test(filter = "cli-export")`. Expected: the new tests FAIL.
- [ ] **Step 3:** Implement the command-line side.
- [ ] **Step 4:** Implement the app side.
- [ ] **Step 5:** Run the tests. Expected: PASS; whole suite 0 failures.
- [ ] **Step 6: Browser check `dev/cli_mode/actions_s3_export.R`** on a scratch copy of the export project used by group `g6` (default thresholds flag samples there). Started through `cli_run_app()` with the export focus:
  1. Export tab active, outlier review window open for the group, primary button reads "Done reviewing".
  2. "Done reviewing": window closes, notice shown, no file appears under `<out>/export/<group>` and no `export_time_stamp` changes.
  3. Edit one flagged gene through the review's edit link and come back ("Back to Review"): the review reopens recomputed, as in a normal launch.
  4. Toolbar Export Data is disabled and `Shiny.setInputValue('export', 1, {priority: 'event'})` opens nothing.
  5. Thresholds loosened in the saved export settings so nothing is flagged: the "Nothing is flagged now" alert, no files written.
  6. Focus on a group name that does not exist: the "nothing to compare" alert, no error in the R log.
- [ ] **Step 7: App regression.** Group `g6` (export with the outlier review on, both project types) on the branch and on the Task 2 commit: files and rows identical.
- [ ] **Step 8:** Commit `cli: review flagged export groups in the app`.

---

### Task 5: Remote path, end-to-end run, docs

**Files:** Create `dev/cli_mode/e2e_s3.sh`. Modify `vignettes/Command-Line.Rmd`, `NEWS.md`, `dev/cli_mode/README.md`, and any code the checks below show to be wrong (with a test).

**Interfaces, consumes:** everything above, through the installed `mitopilot` command only.

- [ ] **Step 1: Install the branch build** (`devtools::install(quick = TRUE, upgrade = FALSE)`, `MitoPilot::install_cli(dir = <scratch bin>)`), as in `dev/cli_mode/README.md`.
- [ ] **Step 2: Remote path by loopback.** With `SSH_CONNECTION` set in the environment, run `mitopilot review` on a scratch project with two parked samples, answers fed from a pseudo-terminal (`script -qc`), choosing "open in app" for both. Check: the tunnel command and link are printed; both launches use the same port; chromote connected to `http://127.0.0.1:<port>` sees sample 1 focused, then after closing and the second launch sees sample 2 on the same address; the terminal prints the change line after each close. Then repeat one launch and send Ctrl-C instead of opening the link: the command prints "App stopped.", shows the same sample's menu, and the port is free again (`ss -ltn`).
- [ ] **Step 3: `--port` taken.** Start any listener on a port, run `mitopilot app --port <that port>`: exit 1, message names the port, nothing started.
- [ ] **Step 4: End-to-end script `dev/cli_mode/e2e_s3.sh`** on the stage 1 end-to-end reads project after `auto` (5 samples: 2 exported, 3 parked): `mitopilot review` with scripted answers: failed sample -> run again with same settings; two-path sample -> open in app, pick a path and lock it in the browser (chromote), close; linear sample -> accept anyway with a reason. Expected: exit 0 from `review`; `mitopilot status --json` shows the linear sample accepted by `override`, the two-path sample accepted by `manual`, the failed sample waiting; `review_log` has one override row with the reason. Then `mitopilot export <group>` on a group with flagged samples, answer "review in app", close the browser without changes, answer cancel: exit 2, no new files. Also one `review` launch where a settings set is changed in the app for a second, already finished sample: after closing, the terminal prints "1 other unit(s) queued to run again". Record the transcript in `dev/cli_mode/README.md`.
- [ ] **Step 5: Whole-branch app regression.** Groups `g14`, `g5`, `g6` and the three stage 2 scripts (`actions_s2_reads.R`, `actions_s2_userasmb.R`, `actions_s2_annotate.R`) on the branch against the commit stage 3 started from (`6a426d67`): all identical. Save the report as `dev/cli_mode/s3_integration_clickthrough.md`.
- [ ] **Step 6: Docs.** In `vignettes/Command-Line.Rmd`: replace the "not here yet" note near the top and the "What is coming later" section with a section "Reviewing parked samples" covering `mitopilot review` (the menu, what each choice does, a short sample session copied from Step 4), opening the app from a remote session (tunnel, one port for the whole walk-through, `--host`, `--port`, `--no-browser`), what is switched off in the app when it is started from the command line and why, `mitopilot app`, and the "review in app" choice at export. Plain language, no function names. Add `review` and `app` to the command table. NEWS.md: one entry for `mitopilot review`, one for `mitopilot app`, one for the export choice.
- [ ] **Step 7:** `devtools::test()`: 0 failures. `devtools::build_vignettes()` or the project's usual vignette check renders `Command-Line.Rmd` without error.
- [ ] **Step 8:** Commit `cli: stage 3 docs and end-to-end checks`.

---

## Not in this plan

- Real scheduler testing and the container image rebuild (owner's, carried from stage 1).
- A terminal route for anything the spec keeps in the app (gene ends, consensus, joins, alignment fixes).
- Exact-match table filtering, or keeping the ID filter across a full table redraw.
- Open owner questions from the stage 1 and 2 ledgers (control-region parking, extra genes, details-window Lock button). None blocks stage 3.
