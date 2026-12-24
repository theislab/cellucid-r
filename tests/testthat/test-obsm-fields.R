# The obsm column name rule (R/obsm-fields.R) against the shared cases the
# web app and cellucid-python run (obsm-column-fields.json).

test_that("the obsm column name rule gives the shared cases' fields, unlisted columns and parses", {
  expect_shared_file("tests/testthat/fixtures/obsm_column_fields.json", "tests/fixtures/obsm-column-fields.json")
  document <- jsonlite::read_json(testthat::test_path("fixtures", "obsm_column_fields.json"), simplifyVector = FALSE)
  expect_identical(document$schema, 1L)
  # A field as the fixture writes it: an array's column a number, a frame's a name.
  as_json <- function(items) lapply(items, function(item) {
    item$column <- if (is.numeric(item$column)) as.integer(item$column) else item$column
    item
  })
  for (case in document$cases) {
    listed <- cellucid:::.obsm_column_fields(case$entries, unlist(case$obsKeys))
    expect_identical(as_json(listed$fields), as_json(case$fields), info = case$name)
    expect_identical(as_json(listed$unlisted), as_json(case$unlisted), info = case$name)
    for (parse in case$parse) {
      named <- cellucid:::.parse_obsm_column_key(parse$key, case$entries)
      expect_identical(if (is.null(named)) NULL else as_json(list(named))[[1L]], if (is.null(parse$names)) NULL else as_json(list(parse$names))[[1L]],
                       info = paste(case$name, parse$key))
    }
  }
})

test_that("the uns lists that may name an array's columns, and which list names them, are the shared cases'", {
  document <- jsonlite::read_json(testthat::test_path("fixtures", "obsm_column_fields.json"), simplifyVector = FALSE)
  for (case in document$nameLists) expect_identical(cellucid:::.obsm_name_lists(case$key), as.character(unlist(case$lists)), info = case$key)
  for (case in document$names) {
    expected <- if (is.null(case$names)) NULL else as.character(unlist(case$names))
    expect_identical(cellucid:::.obsm_column_names(as.character(unlist(case$list)), case$width), expected, info = paste(unlist(case$list), collapse = " "))
  }
})

test_that("an object's obsm elements are entries of the rule, and a column is read by its name", {
  obsm <- list(X_pca = matrix(1:6, ncol = 3L), fates = data.frame(Alpha = c(0.1, 0.2), `Beta cells` = c(0.9, 0.8), check.names = FALSE),
               velocity_length = c(5, 6))
  entries <- cellucid:::.obsm_entries_of(obsm)
  expect_identical(entries, list(list(key = "X_pca", kind = "array", width = 3L), list(key = "fates", kind = "frame", columns = c("Alpha", "Beta cells")),
                                 list(key = "velocity_length", kind = "array", width = 1L)))
  read <- function(key) cellucid:::.obsm_column_values(obsm, cellucid:::.parse_obsm_column_key(key, entries))
  expect_identical(read("X_pca[2]"), 5:6)
  expect_identical(read("fates[Beta cells]"), c(0.9, 0.8))
  expect_identical(read("velocity_length[0]"), c(5, 6))
  expect_identical(cellucid:::.unlisted_obsm_column_words(list(key = "X_pca[0]", obsm = "X_pca", column = 0L, reason = "obs")),
                   "obsm['X_pca'] column 0 is not listed: obs holds a column named X_pca[0].")
})
