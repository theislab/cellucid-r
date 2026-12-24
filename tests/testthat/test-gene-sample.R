# The gene sample, as R reads it: a large dataset stored cell by cell opens
# every cell on the map in the viewer and reads a gene for a sample of the
# open cells (the first in their order). A session's `genes` record and the
# `color_by` event's `cells_read` are checked as the web app
# (decodeGeneSampleRecord, notifyColorBy) and cellucid-python
# (tests/test_gene_sample_contract.py) check them.

genes_record <- list(cells = 40, order = list(method = "blocks", seed = 0, blockSize = 19), digest = "0123456789abcdef")

test_that("a session's gene sample is read as recorded", {
  read <- cellucid:::.session_genes(genes_record, 100)
  expect_identical(read$cells, 40)
  expect_identical(read$order$blockSize, 19)
  expect_identical(read$digest, "0123456789abcdef")
  expect_null(cellucid:::.session_genes(utils::modifyList(genes_record, list(order = NULL), keep.null = TRUE), 100)$order)
})

test_that("a session's gene sample out of its contract is refused by the code of the rule", {
  refused <- function(genes, code) expect_session_refusal(cellucid:::.session_genes(genes, 100), code, info = code)
  refused(utils::modifyList(genes_record, list(cells = 100)), "session-genes-cells")
  refused(utils::modifyList(genes_record, list(cells = 0)), "session-genes-cells")
  refused(utils::modifyList(genes_record, list(cells = TRUE)), "session-genes-cells")
  refused(c(genes_record, list(extra = 1)), "record-keys")
  listed <- genes_record
  listed$order <- list(0, 19)
  refused(listed, "record-type")
  refused(utils::modifyList(genes_record, list(order = list(method = "uniform", seed = 0, blockSize = 19))), "cell-order-method")
  refused(utils::modifyList(genes_record, list(order = list(method = "blocks", seed = -1, blockSize = 19))), "cell-order-seed")
  refused(utils::modifyList(genes_record, list(order = list(method = "blocks", seed = 0, blockSize = 0))), "cell-order-block-size")
  refused(utils::modifyList(genes_record, list(digest = "ABC")), "session-digest-format")
})

test_that("color_by says the cells a gene is read for, and only for a gene", {
  event <- cellucid:::.parse_viewer_event(
    "{\"type\":\"color_by\",\"field\":\"ENSG00000168484\",\"source\":\"var\",\"symbol\":\"SFTPC\",\"cells_read\":40000}"
  )
  expect_identical(as.numeric(event$payload$cells_read), 40000)
  refused <- function(text, code) expect_protocol_refusal(cellucid:::.parse_viewer_event(text), code, info = text)
  refused("{\"type\":\"color_by\",\"field\":\"leiden\",\"source\":\"obs\",\"symbol\":null,\"cells_read\":3}", "host-color-by-cells")
  refused("{\"type\":\"color_by\",\"field\":\"g\",\"source\":\"var\",\"symbol\":null,\"cells_read\":-1}", "host-integer")
  refused("{\"type\":\"color_by\",\"field\":\"g\",\"source\":\"var\",\"symbol\":null}", "record-keys")
})
