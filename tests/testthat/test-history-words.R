# A history in words: the methods paragraph and the pseudocode, by the web
# app's rules (app/history/exports/{methods,pseudocode}.js) -- cellucid-python's
# tests/test_history_words.py, string for string.
#
# The golden history pins the text of three branches of its annotation history
# byte for byte (test-sessions.R). These tests cover the wording rules the
# golden branches do not reach, on the golden history's own steps changed: a
# squashed step of each cause (recording paused, steps merged, the history
# cleared, a state shared) listed in the methods and kept as a pseudocode
# comment, the sentence that says a squashed step holds only its result,
# everyone who acted while recording was paused, and the "Before"/"After"
# headings around a group.

words_history <- function() {
  cellucid_history(cellucid_read_session(testthat::test_path("fixtures", "history_golden", "history_golden.cellucid-session")), "Annotation")
}
# The Scratch branch up to its paused period (s14).
words_path <- function(history) .history_path(history, "s14")
words_dataset <- list(name = "History golden", cells = 600L, genes = 4L)
words_opening <- paste0(
  "Single-cell data were explored interactively in Cellucid. The dataset “History golden” (600 cells and 4 genes) was",
  " opened in full."
)
words_complete <- "The complete history, with every parameter, can be reopened from the accompanying Cellucid session file."

test_that("squash phrases", {
  phrase <- function(cause, count) .history_squash_phrase(list(cause = cause, count = count, by = list(), carried = list(notes = list(), bookmarks = list())))
  expect_identical(phrase("paused", NULL), "Changes made with recording paused")
  expect_identical(phrase("steps", 3L), "3 steps merged into one")
  expect_identical(phrase("clear", 9L), "A fresh start from the state reached before the history was cleared")
  expect_identical(phrase("share", NULL), "A shared state, received without its history")
})

test_that("a paused period that changed the data is listed and said plainly", {
  history <- words_history()
  scratch <- words_path(history)
  # Recording was paused while the filters and the colors changed (the person and a notebook acted).
  scratch[[length(scratch)]]$touches <- list("filters", "colors")
  text <- .history_methods_paragraph(scratch, words_dataset, NULL, list(), history$groups)
  expect_identical(text, paste(c(
    paste0(words_opening, " The 6 steps applied are listed below, in order.",
           " For step 6, only the state it reached was kept, not the operations that led to it.",
           " 1 further step only changed what is shown (the camera, colors, panels, display settings) and is not listed. ",
           words_complete),
    "Before QC\nThe following 1 step was applied: (1) renamed NK cell to NK in cell_type.",
    paste0("QC\nThe following 2 steps were applied, in this order: (2) highlighted 40 cells as \"Doublets\" on page \"QC\";",
           " (3) added the continuous column score. Steps 2–3 were taken by a Python notebook through the Cellucid viewer API."),
    paste0("After QC\nThe following 3 steps were applied, in this order: (4) ran Marker genes; (5) kept the gene set T cell",
           " markers (2 genes); (6) changes made with recording paused (filters, colors). Steps 4–5 were taken by an AI",
           " assistant (Claude, claude-sonnet-4-6) at the user's request, and step 6 by a Python notebook through the",
           " Cellucid viewer API.")
  ), collapse = "\n\n"))
})

test_that("the seeds of the steps that drew are named, by seed", {
  path <- words_path(words_history())
  step <- Find(function(step) identical(step$type, "category.rename"), path)
  computed <- Map(function(name, params) {
    step$id <- name
    step$type <- paste0("compute.", name)
    step$params <- params
    step$sentence <- paste("Ran", name)
    step
  }, c("pca", "qc-metrics", "leiden", "keep", "liana"), list(
    list(random_state = 0), list(percent_top = 50), list(random_state = 0), list(seed = 0), list(seed = 1337)
  ))
  said <- function(steps) .history_methods_paragraph(c(path[1L], unname(steps)), words_dataset, NULL, list())
  expect_match(said(computed), paste(
    "(5) ran liana. The random draws of steps 1 and 3–4 used the seed 0, those of step 5 the seed 1337.", words_complete
  ), fixed = TRUE)
  expect_no_match(said(computed[2L]), "seed")
})

test_that("each squash cause in the methods and the pseudocode", {
  history <- words_history()
  scratch <- words_path(history)
  root <- scratch[[1L]]
  paused <- scratch[[length(scratch)]]
  cases <- list(
    steps = list(3L, "3 steps merged into one"),
    clear = list(5L, "a fresh start from the state reached before the history was cleared"),
    share = list(NULL, "a shared state, received without its history")
  )
  for (cause in names(cases)) {
    said <- cases[[cause]][[2L]]
    step <- paused
    step$parent <- root$id
    step["group"] <- list(NULL)
    step["bookmark"] <- list(NULL)
    step$touches <- list("field-overlays", "highlights")
    step$squashed <- list(cause = cause, count = cases[[cause]][[1L]], by = if (identical(cause, "share")) list() else list(paused$by),
                         carried = list(notes = list(), bookmarks = list()))
    expect_identical(.history_methods_paragraph(list(root, step), words_dataset, NULL, list()), paste0(
      words_opening, " The following 1 step was applied: (1) ", said, " (fields and labels, highlights).",
      " For step 1, only the state it reached was kept, not the operations that led to it. ", words_complete
    ))
    expect_identical(.history_pseudocode_text(list(root, step), NULL, NULL, "T", "B"), paste0(
      "# Cellucid\n# History \"T\", branch \"B\": 1 step\n",
      "# ", toupper(substring(said, 1L, 1L)), substring(said, 2L), ": Fields and labels, Highlights (values only)\n"
    ))
  }
})

test_that("what only shows is counted, and what came to nothing is left out", {
  path <- words_path(words_history())
  from <- Find(function(step) identical(step$type, "category.rename"), path)
  # A step: its action, its sentence, the domain it changed, and that domain's value before and after it.
  did <- function(action, sentence, domain, before, after, ...) {
    own <- list(
      type = action, params = list(), sentence = sentence, group = NULL, touches = list(domain),
      before = stats::setNames(list(before), domain), after = stats::setNames(list(after), domain), ...
    )
    c(from[setdiff(names(from), names(own))], own)
  }
  said <- function(...) {
    steps <- list(...)
    for (at in seq_along(steps)) steps[[at]]$id <- paste0("s", at)
    .history_methods_paragraph(c(path[1L], steps), words_dataset, NULL, list())
  }
  told <- function(...) regmatches(text <- said(...), gregexpr("\\([0-9]+\\) [^;.]+", text))[[1L]]
  hide <- function(what, before, after) did("filter.category.visibility", what, "filters", before, after)
  ranged <- function(low, before, after, ...) {
    did("filter.continuous.range", paste0("Showed n_genes from ", low, " to 9"), "filters", before, after, coalesce_key = "filter.continuous.range:n_genes", ...)
  }
  colored <- did("color.by", "Colored by outlier", "active-field", "a", "b")
  steps <- list(
    hide("Hid true of outlier", "all", "outlier"), colored, hide("Showed true of outlier", "outlier", "all"),
    did("analysis.open", "Opened Marker genes", "analysis", "x", "y"), hide("Hid true of outlier", "all", "outlier"),
    did("analysis.run", "Ran Marker genes", "analysis", "y", "ran")
  )
  expect_identical(do.call(told, steps), c("(1) hid true of outlier", "(2) ran Marker genes"))
  expect_match(do.call(said, steps), paste0(
    " 2 further steps only changed what is shown (the camera, colors, panels, display settings) and are not listed.",
    " 2 further steps were undone or set again by a later one and are not listed. "
  ), fixed = TRUE)
  # A result computed in between, or a view kept, holds what was hidden then: every step is told.
  expect_length(told(hide("Hid A", "0", "A"), did("compute.pca", "Computed PCA", "computed", "c0", "c1"), hide("Showed A", "A", "0")), 3L)
  expect_length(told(hide("Hid A", "0", "A"), did("view.keep", "Kept the view", "views", "v0", "v1"), hide("Showed A", "A", "0")), 2L)
  expect_identical(told(ranged(1L, "0", "1"), colored, ranged(2L, "1", "2")), "(1) showed n_genes from 2 to 9")
  expect_length(told(ranged(1L, "0", "1", views = list("View 1")), ranged(2L, "1", "2", views = list("View 2"))), 2L)
  # An action this version does not know is told: nothing says it only shows.
  expect_length(told(did("shape.draw", "Drew a shape", "highlights", "0", "1")), 1L)
})

test_that("a squashed step that only presented is counted", {
  history <- words_history()
  path <- words_path(history)
  text <- .history_methods_paragraph(path, words_dataset, NULL, list(), history$groups)
  expect_true(grepl("2 further steps only changed what is shown (the camera, colors, panels, display settings) and are not listed.", text, fixed = TRUE))
  expect_false(grepl("recording paused", text, fixed = TRUE))
  expect_true(endsWith(.history_pseudocode_text(path, NULL, NULL, "T", "B", groups = history$groups),
                       "# Changes made with recording paused: Colors, Settings (values only)\n"))
})

test_that("a share of the cells is written as the web app writes it", {
  # formatShare (cellucid/assets/js/utils/format-units.js): whole from 10%, never 100% short of
  # every cell; two significant figures below, so 5.5% is "5.5%" here as in the web app, not "6%".
  history <- words_history()
  root <- words_path(history)[1L]
  cases <- list(c(2000, "10%"), c(1100, "5.5%"), c(19999, "99%"), c(3, "0.015%"), c(19900, "99%"))
  for (case in cases) {
    open <- as.numeric(case[[1L]])
    dataset <- list(name = "History golden", cells = 20000L, genes = 4L, open_cells = list(open = open, of = 20000, method = "uniform", seed = 0L))
    text <- .history_methods_paragraph(root, dataset, NULL, list())
    expect_match(text, paste0("was opened on ", format(open, big.mark = ",", scientific = FALSE), " of its 20,000 cells (", case[[2L]], ")"), fixed = TRUE, info = case[[2L]])
  }
})
