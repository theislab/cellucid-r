# The AnnData round-trip matrix: every case of the shared case table whose
# driver is cellucid-r (helper-round-trip.R says how a case runs), and the
# canonical dump (helper-round-trip-dump.R) against what each file holds.

test_that("the case table is the web app's, byte for byte", {
  expect_shared_file("tests/testthat/fixtures/anndata_round_trip.json", "tests/fixtures/anndata-round-trip.json")
})

# One step of a case: the object after each entry of a golden applied, every
# plan compared row for row with the golden's (failures as plan:<entry>), or
# the store cellucid_prepare() writes of it.
run_round_trip_step <- function(step, state, golden, kase) {
  if (identical(step$writer, "r")) {
    for (entry_name in unlist(step$entries)) {
      entry <- golden$entries[[entry_name]]
      plan <- cellucid_apply_session(state$object, golden$session, tracker = entry$tracker, branch = entry$branch, step = entry$step,
                                     overwrite = isTRUE(entry$overwrite))
      why <- character()
      if (!identical(list(plan$tracker, plan$branch, plan$step), unname(entry$expect))) why <- c(why, "not the step the golden names")
      if (!identical(plan$session_sha256, golden$expected$sha256)) why <- c(why, "another session's SHA-256")
      if (!identical(as_json_value(lapply(plan$requires, as.list)), entry$requires)) why <- c(why, "requires other elements")
      rows <- plan_rows(plan)
      if (!identical(as_json_value(rows), entry$rows)) {
        wrong <- which(!vapply(seq_along(rows), function(at) identical(as_json_value(rows[at]), entry$rows[at]), logical(1L)))
        why <- c(why, paste0("rows ", paste(utils::head(vapply(wrong, function(at) rows[[at]]$name %||% "?", ""), 8L), collapse = ", "),
                             " differ (", length(rows), " rows, the golden's ", length(entry$rows), ")"))
      }
      # The gene sets' columns of the var the step's mapping reads, as the web app and cellucid-python write them.
      written <- attr(plan, "cellucid_context")$writes$var_columns
      if (!identical(lapply(written, function(column) list(name = column$name, values = as.list(column$values))), entry$var_columns)) {
        why <- c(why, "the gene sets' var columns differ")
      }
      state$object <- cellucid_apply_plan(plan)
      if (!identical(attr(state$object, "cellucid_apply_report")$applied, entry$applied)) why <- c(why, "applied is not the golden's")
      if (length(why) > 0L) state$failures[[paste0("plan:", entry_name)]] <- paste0("plan:", entry_name, ": ", paste(why, collapse = "; "))
    }
    state$last <- golden$entries[[utils::tail(unlist(step$entries), 1L)]]
    return(state)
  }
  if (identical(step$writer, "prepare-r")) {
    state$written <- tempfile("cellucid_round_trip_", fileext = ".zarr")
    suppressMessages(cellucid_prepare(state$written, format = "zarr", data = state$object, dataset_id = kase$input, dataset_name = kase$input))
    return(state)
  }
  stop("No writer ", step$writer, " is run by this driver.", call. = FALSE)
}

test_that("an open mark is held by a failure, dropped by a pass, and left undecided by a call that was not run", {
  kase <- list(open = list(list(entry = "outside:a-call", reader = "seurat", elements = list("obsp/a", "obsp/b", "obsp/c"))))
  held <- round_trip_held_open(kase, "seurat", c(`obsp/a` = "obsp/a: fails", `obsp/c` = "obsp/c: fails elsewhere"),
                               c(`obsp/c` = "obsp/c: a-call not run (no tool)"))
  # obsp/a's failure holds the mark; obsp/b passed, an unrecorded fix; obsp/c's call was not run, so its other failure stays.
  expect_identical(held$failures, c(`obsp/c` = "obsp/c: fails elsewhere"))
  expect_length(held$fixed, 1L)
  expect_true(startsWith(held$fixed, "obsp/b "))
  expect_length(held$not_run, 1L)
  expect_true(startsWith(held$not_run, "obsp/c: a-call not run (no tool)"))
})

table <- round_trip_table()
structures <- jsonlite::read_json(system.file("computed_structures.json", package = "cellucid"), simplifyVector = FALSE)

for (kase in round_trip_cases(table)) {
  test_that(paste("round trip:", kase$id), {
    # The core cases run everywhere the web checkout is; the rest are the full run's (minutes, not seconds).
    if (!identical(kase$tier, "core")) skip_on_cran()
    skip_without_sce()
    input <- table$inputs[[kase$input]]
    if (identical(input$class, "Seurat")) {
      skip_without_seurat()
      # The Seurat fixtures hold SeuratObject 5 assays (Assay5), a class SeuratObject 4 does not have.
      skip_if_not_installed("SeuratObject", minimum_version = "5.0.0")
    }
    if ("seurat" %in% kase$readers) skip_if_not_installed("Seurat")
    if ("anndataR" %in% kase$readers) {
      # The prepared store is a Zarr store: anndataR reads Zarr from 1.1.3 (the 1.2 release, Bioconductor 3.23),
      # through Rarr. Its Seurat object needs Seurat as well, a call reported as not run where Seurat is absent.
      skip_if_not_installed("anndataR", minimum_version = "1.1.3")
      skip_if_not_installed("Rarr")
    }
    state <- list(object = round_trip_input(input), failures = character())
    # An input file is read where every package its classes name is installed: a SingleCellExperiment written by
    # Bioconductor 3.22 or later names Seqinfo, which an older Bioconductor does not have.
    absent <- Filter(function(package) !requireNamespace(package, quietly = TRUE), round_trip_class_packages(state$object))
    if (length(absent) > 0L) skip(paste0(input$fixture, " holds classes of ", paste(absent, collapse = ", "), ", not installed here (a newer release wrote it)"))
    golden <- if (!is.null(kase$session)) round_trip_golden(table, kase$session)
    for (step in kase$steps) state <- run_round_trip_step(step, state, golden, kase)
    # A call this machine cannot make is not run: the case checks the rest, then skips saying so.
    not_run <- character()
    for (reader in unlist(kase$readers)) {
      failures <- state$failures
      skipped <- character()
      if (reader %in% c("sce", "seurat")) {
        expectation <- table$expectations[[kase$expect]]
        valid <- tryCatch(isTRUE(methods::validObject(state$object)), error = function(error) conditionMessage(error))
        if (!isTRUE(valid)) failures[["validObject"]] <- paste0("validObject: ", valid)
        failures <- c(failures, round_trip_object_failures(state$object, kase, expectation, golden))
        if (identical(reader, "seurat")) {
          calls <- round_trip_seurat_calls(state$object, expectation, structures)
          failures <- c(failures, calls$failures)
          skipped <- calls$not_run
        }
        size <- round_trip_report_size(state$object, golden, state$last)
        if (nzchar(size)) failures[["check:report-size"]] <- size
      } else if (identical(reader, "anndataR")) {
        checked <- round_trip_prepared_failures(state$written, state$object, input, kase, table, table$expectations[[kase$expect]])
        failures <- c(failures, checked$failures)
        skipped <- checked$not_run
      } else {
        stop("No reader ", reader, " is run by this driver.", call. = FALSE)
      }
      not_run <- c(not_run, expect_round_trip(kase, reader, failures, skipped))
    }
    if (length(not_run) > 0L) skip(paste0(kase$id, ": ", paste(not_run, collapse = "; ")))
  })
}
