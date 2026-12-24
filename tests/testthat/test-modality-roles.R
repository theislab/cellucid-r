# What a modality measures, told by its name (R/modality-roles.R), against the
# shared cases the web app and cellucid-python run (modality-roles.json).

test_that("every name measures what the shared cases say", {
  expect_shared_file("tests/testthat/fixtures/modality_roles.json", "tests/fixtures/modality-roles.json")
  document <- jsonlite::read_json(testthat::test_path("fixtures", "modality_roles.json"), simplifyVector = FALSE)
  expect_identical(document$schema, 1L)
  expect_identical(document$genes, cellucid:::.genes_modality)
  expect_identical(unlist(document$tableModalities), cellucid:::.table_modalities)
  for (case in document$roles) expect_identical(cellucid:::.modality_role(case$name), case$role, info = case$name)
  for (case in document$tables) expect_identical(cellucid:::.table_role(case$key), case$role, info = case$key)
})

test_that("an object that holds no embedding has no table of proteins beside its genes", {
  expect_identical(cellucid:::.feature_tables(list(), NULL), list())
  expect_identical(cellucid:::.feature_tables(NULL, NULL), list())
})
