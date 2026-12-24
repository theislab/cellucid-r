# Whether an expression matrix's values, not all whole, are counts a program
# estimated.
#
# RSEM, kallisto, Salmon, alevin and STARsolo's EM share a read several genes
# might have given among them, so their counts hold fractions. A cell's total of
# such counts holds them too, and a column of totals the caller names
# (total_counts =) is recorded for them as for whole counts (R/total-counts.R).
#
# The rule is the web app's, which asks it of every matrix it opens
# (assets/js/data/anndata/log1p-evidence.js showsCounts): among a few cells'
# values, whole numbers of several sizes, more than an accident leaves and with
# no common divisor, beside values that are no function of whole numbers (a
# square root, a log1p). Values scaled, smoothed or corrected for ambient reads
# do not show it. cellucid-python judges the same
# (prepare_data/_estimated_counts.py); one fixture holds the three to it
# (estimated_counts_conformance.json).

# How many cells are looked at, and how many of each one's distinct values, its
# smallest and of the larger ones; and how many values that makes, of more cells
# where each holds few. They are taken from the matrix's first cells: enough
# where most droplets are empty.
.few_cells_count <- 16L
.few_values <- 16L
.few_further <- 48L
.few_looked_at <- .few_cells_count * (.few_values + .few_further)
.few_taken_from <- 256L

# So few different whole numbers may be a ceiling or a marker, not counts.
.counts_different <- 3L
# log10 of the chance of an accident under which values show something.
.shown_by_accident <- -12
# A cell whose smallest value is of two, three or four counts still shows its unit.
.multiple_units <- 1:4
# What turns a value logged in e, 2 or 10 into its natural log.
.logged_scales <- c(1, log(2), log(10))
# The rounding of one value, a share of it: single precision, which every matrix
# with fractions is stored in.
.value_rounding <- 2^-24

.nearest_whole <- function(numbers) floor(numbers + 0.5)

# Each cell's distinct values above 0, ascending: the smallest `.few_values` and
# `.few_further` spread evenly over the larger ones, of the cells that hold most
# different ones.
.few_cells <- function(cells, values) {
  held <- which(values > 0)
  rows <- lapply(split(values[held], cells[held]), function(own) sort(unique(own)))
  few <- list()
  taken <- 0L
  for (own in rows[order(-lengths(rows), method = "radix")]) {
    if (length(few) >= .few_cells_count && taken >= .few_looked_at) break
    larger <- length(own) - .few_values
    if (larger > .few_further) {
      own <- own[c(seq_len(.few_values), .few_values + 1 + floor((seq_len(.few_further) - 1) * larger / .few_further))]
    }
    few[[length(few) + 1L]] <- own
    taken <- taken + length(own)
  }
  few
}

# The step of the decimals the values are rounded to (0.001), or 0: exact to their type.
.decimal_step <- function(values) {
  for (decimals in 1:6) {
    scaled <- values * 10^decimals
    if (all(abs(scaled - .nearest_whole(scaled)) <= 2 * .value_rounding * scaled)) return(10^-decimals)
  }
  0
}

# log10 of the chance that one cell's values, undone by `scale` (NA: as they
# stand), are whole multiples of one number by accident; NaN when they are not,
# NULL when they cannot tell.
.multiples_by_accident <- function(cell, scale, step) {
  off <- pmax(2 * .value_rounding * cell, step / 2)
  if (is.na(scale)) {
    number <- cell
    share <- off / cell
  } else {
    number <- expm1(cell * scale)
    share <- (number + 1) * scale * off / number + 2 * .value_rounding
  }
  ratio <- number[-1L] / number[[1L]]
  error <- ratio * (share[-1L] + share[[1L]])
  # Two values their rounding alone sets apart are one; a ratio known to an eighth at best may fit any unit.
  told <- which(error < 1 / 8 & ratio - 1 > 2 * error)
  if (length(told) == 0L) return(NULL)
  ratio <- ratio[told]
  error <- error[told]
  for (unit in .multiple_units) {
    if (all(abs(ratio * unit - .nearest_whole(ratio * unit)) <= error * unit)) {
      return(log10(length(.multiple_units)) + sum(log10(pmin(1, 2 * error * unit))))
    }
  }
  NaN
}

# Whether most cells that can tell hold whole multiples of one number, read so, and could not by accident.
.are_multiples <- function(cells, scale, step) {
  telling <- unlist(lapply(cells, .multiples_by_accident, scale = scale, step = step))
  fitting <- telling[!is.nan(telling)]
  2 * length(fitting) > length(telling) && sum(fitting) <= .shown_by_accident
}

.is_whole <- function(numbers, within) {
  nearest <- .nearest_whole(numbers)
  nearest > 0 & abs(numbers - nearest) <= within
}

# log10 of the chance that as many of `numbers` are whole by accident (its upper
# bound, Chernoff's), 0 when no more are than expected: `within`, how close to a
# whole number one is it; `off`, how far off it may be. One known to an eighth at
# best tells nothing.
.whole_by_accident <- function(numbers, off, within) {
  known <- which(2 * off < 1 / 8)
  expected <- sum(2 * off[known])
  whole <- sum(.is_whole(numbers[known], within[known]))
  if (whole <= expected) 0 else (whole - expected + whole * log(expected / whole)) / log(10)
}

.common_divisor <- function(numbers) {
  Reduce(function(a, b) {
    while (b != 0) {
      rest <- a %% b
      a <- b
      b <- rest
    }
    a
  }, numbers)
}

# Whether a few cells' values (.few_cells()), not all whole, are counts all the
# same, some of them estimates.
.show_counts <- function(cells) {
  if (length(cells) == 0L) return(FALSE)
  smallest <- lapply(utils::head(cells, .few_cells_count), utils::head, .few_values)
  step <- .decimal_step(unlist(smallest))
  readings <- c(NA, .logged_scales)
  read_so <- readings[vapply(readings, function(scale) .are_multiples(smallest, scale, step), logical(1L))]
  # Log1p of whole multiples of one number, in one base and in no other reading.
  if (length(read_so) == 1L && !is.na(read_so)) return(FALSE)
  # As they stand multiples of one number, as counts times a half or a third are: counts only where most cells hold whole ones.
  multiples <- length(read_so) == 1L
  values <- unlist(cells)
  exact <- 2 * .value_rounding * values
  whole <- .is_whole(values, exact)
  wholes <- unique(values[whole])
  if (length(wholes) < .counts_different || .common_divisor(.nearest_whole(wholes)) > 1) return(FALSE)
  others <- 1 - sum(whole) / length(values)
  expected <- if (multiples) length(cells) else sum(1 - others^lengths(cells))
  if (2 * sum(vapply(split(whole, rep.int(seq_along(cells), lengths(cells))), any, logical(1L))) <= expected) return(FALSE)
  off <- pmax(exact, .decimal_step(values) / 2)
  if (.whole_by_accident(values, off, exact) > .shown_by_accident) return(FALSE)
  # The fractions are not made of whole numbers in a way that leaves some whole: a square root, a log1p.
  fractions <- values[!whole]
  off <- off[!whole]
  made_of_whole <- function(number, slope) {
    far <- slope * off + 2 * .value_rounding * number
    .whole_by_accident(number, far, far) <= .shown_by_accident
  }
  if (made_of_whole(fractions^2, 2 * fractions)) return(FALSE)
  !any(vapply(.logged_scales, function(scale) {
    number <- expm1(fractions * scale)
    made_of_whole(number, (number + 1) * scale)
  }, logical(1L)))
}

# The few cells looked at of an .expression_input(), of the genes kept.
.expression_few_cells <- function(expression) {
  first <- .first_cell_values(expression, min(.expression_dims(expression)[[1L]], .few_taken_from), single = TRUE)
  .few_cells(first$cell, first$value)
}

# Whether an .expression_input(), none of its values below 0, holds counts a
# program estimated, as the values of its first cells show.
.expression_shows_counts <- function(expression) .show_counts(.expression_few_cells(expression))
