# The complete surface of src/ (registered in src/init.c): every .Call() of
# the package, so the R side of the native contract is readable in one screen.

# src/crc32.c: the CRC-32 of a raw vector, continuing from `previous` (the CRC
# of the bytes before it, 0 for none). The ZIP writer in zip.R needs it, and
# so does the gzip framing of a Zarr format 3 chunk (zarr-store.R).
.native_crc32 <- function(bytes, previous = 0) {
  .Call(C_cellucid_crc32, bytes, as.double(previous))
}

# src/deflate.c: each raw vector of `chunks` as one zlib stream at `level`
# (what memCompress(type = "gzip") makes), compressed on `threads` threads.
.native_deflate_chunks <- function(chunks, level, threads) {
  .Call(C_cellucid_deflate_chunks, chunks, as.integer(level), as.integer(threads))
}

# src/random.c: `n` bytes from the operating system's cryptographic random
# generator; R's own generator (and the caller's .Random.seed) is not used.
.native_random_bytes <- function(n) {
  .Call(C_cellucid_random_bytes, as.double(n))
}

# src/sha256.c: the SHA-256 of a raw vector, as lower-case hex; the web
# build's inventory declares one for every file (web-cache.R).
.native_sha256 <- function(bytes) {
  .Call(C_cellucid_sha256, bytes)
}

# src/cell_digest.c: the 32-bit hash of each text's UTF-8 bytes, as doubles;
# and the digest of some cells, 16 hex digits: `words` a matrix of doubles, a
# row a cell, of 1 to 3 columns (`values`: rounded to float32; else 32-bit
# words as they are), `positions` each cell's original one (0-based; NULL: row
# i is position i - 1).
.native_name_hashes <- function(names) {
  .Call(C_cellucid_name_hashes, enc2utf8(names))
}
.native_cell_digest <- function(words, positions, values) {
  .Call(C_cellucid_cell_digest, words, if (is.null(positions)) NULL else as.double(positions), values)
}

# src/extent.c: one pass over a numeric vector: c(smallest finite value,
# largest finite value, count of values that are not finite, 1 when one is
# zero, 1 when every finite value is whole -- checked only when `whole`,
# count of the missing values, NA and NaN, among those not finite).
.native_extent <- function(values, whole = FALSE) {
  .Call(C_cellucid_extent, values, whole)
}

# src/extent.c: the pointers of a dgCMatrix's transpose over the rows `map`
# keeps (map[row + 1] is its 0-based output row, or -1), from its row indices
# alone: the cumulative count of stored values per output row.
.native_row_pointers <- function(i, map, n_rows) {
  .Call(C_cellucid_row_pointers, i, map, as.double(n_rows))
}

# src/extent.c: .native_extent() over the values of the rows `map` keeps.
.native_kept_extent <- function(matrix, map, whole = FALSE) {
  .Call(C_cellucid_kept_extent, matrix@x, matrix@i, map, whole)
}

# src/latent_outliers.c: one categorical obs column's outlier quantiles in the
# latent space (R/outlier-quantiles.R).
.native_latent_outlier_quantiles <- function(latent, codes, n_categories, min_points) {
  .Call(C_cellucid_latent_outlier_quantiles, latent, codes, n_categories, min_points)
}

# src/session_codecs.c: one gzip (`gzip = TRUE`) or zlib stream inflated to
# exactly `expected` bytes (negative: any size), refusing a truncated,
# longer, shorter or concatenated stream. Base R's memDecompress() never
# returns on two concatenated gzip members, so every inflate goes here. A
# stream it refuses raises a condition of class cellucid_codec_error whose
# `code` is the web app's (codecs/gzip.js: gzip-member, gzip-output-over,
# gzip-output-short); so does a cell set below (codecs/cell-set.js).
.native_inflate <- function(bytes, gzip, expected = -1) {
  .Call(C_cellucid_inflate, bytes, gzip, as.double(expected))
}

# src/session_codecs.c: one cell set (an array chunk of a session stored as
# one, codecs/cell-set.js) as 0-based indices below `cell_count` (at most
# 2^32), strictly increasing, as doubles.
.native_decode_cell_set <- function(payload, cell_count) {
  .Call(C_cellucid_decode_cell_set, payload, as.double(cell_count))
}

# src/chunks.c: one chunk's bytes -- values first .. first + count - 1 of
# `values` (1-based) in `dtype`, little-endian, then zeros to `chunk_length`
# values (the fill value of every fixed-width dtype the package writes).
.native_encode_values <- function(values, first, count, chunk_length, dtype) {
  .Call(C_cellucid_encode_values, values, as.double(first), as.double(count), as.double(chunk_length), dtype)
}

# src/chunks.c: positions first .. last - 1 (0-based) of the gene-major
# arrays of a genes x cells dgCMatrix over the genes it keeps (`map`: each
# row's 0-based output gene or -1; `origin`: each output gene's 0-based row),
# as list(cell index bytes, value bytes), made without transposing the matrix
# or copying the rows it keeps (R/expression-input.R).
# `cells`: the 0-based columns in the order the output rows take them
# (integer(0): the matrix's own); `threads`: the threads the cells are
# shared among (the same bytes on any number).
.native_gene_major_block <- function(matrix, map, origin, pointers, first, last, index_size, dtype,
                                     cells = integer(0), threads = 1L) {
  .Call(C_cellucid_gene_major_block, matrix@i, matrix@p, matrix@x, map, origin, pointers, as.integer(cells),
        as.double(first), as.double(last), as.integer(index_size), dtype, as.integer(threads))
}

# src/chunks.c: positions first .. last - 1 (0-based) of the column-compressed
# arrays of a dgCMatrix whose rows are renumbered (`new_row`, 0-based) and
# whose columns are taken in `column_order` (0-based; integer(0) for their
# own), each column's values ascending by new row; `pointers` are the
# output's column pointers (the matrix's own @p when its columns keep their
# order). A cells x genes expression matrix in priority order, or both axes
# of a symmetric graph. `part` 0 returns list(index bytes, value bytes); 1 or
# 2 only the indices or only the values, zero-padded to `padded` items (one
# chunk).
.native_renumbered_block <- function(matrix, new_row, first, last, index_size, dtype,
                                     column_order = integer(0), pointers = matrix@p, part = 0L, padded = 0) {
  .Call(C_cellucid_renumbered_block, matrix@i, matrix@p, matrix@x, as.integer(new_row),
        as.integer(column_order), pointers, as.double(first), as.double(last), as.integer(index_size), dtype,
        as.integer(part), as.double(padded))
}

# src/chunks.c: bytes offset .. offset + count - 1 (0-based) of `bytes`,
# then zeros to `total` bytes.
.native_raw_slice <- function(bytes, offset, count, total) {
  .Call(C_cellucid_raw_slice, bytes, as.double(offset), as.double(count), as.double(total))
}

# src/chunks.c: a served store's expression matrices laid out gene-major in
# the background (R/expression-input.R, .laid_out_arrays()): start the jobs
# (each a list of a pass's arguments) with two scratch paths a job, each on
# `threads` threads (`park` >= 0 stands every thread that many units into
# its share until unparked: tests); stop them; one job's state, c(state (0
# waiting, 1 running, 2 done, 3 failed), units done, units, seconds, units
# requests passed over themselves, values they copied from the layout);
# bytes offset .. offset + count - 1 of part 1 (cell indices) or 2 (values)
# of a job laid out, zero-padded to `total`; positions first .. last - 1 of
# a job as list(cell index bytes, value bytes) whatever its state (made from
# the layout's progress until it ends).
.native_layouts_start <- function(jobs, paths, threads = 1L, park = -1) {
  .Call(C_cellucid_layouts_start, jobs, enc2native(paths), as.integer(threads), as.double(park))
}
.native_layouts_unpark <- function(layouts) {
  invisible(.Call(C_cellucid_layouts_unpark, layouts))
}
.native_layouts_stop <- function(layouts) {
  invisible(.Call(C_cellucid_layouts_stop, layouts))
}
.native_layout_state <- function(layouts, index) {
  .Call(C_cellucid_layout_state, layouts, as.integer(index))
}
.native_layout_slice <- function(layouts, index, part, offset, count, total) {
  .Call(C_cellucid_layout_slice, layouts, as.integer(index), as.integer(part), as.double(offset), as.double(count),
        as.double(total))
}
.native_layout_block <- function(layouts, index, first, last) {
  .Call(C_cellucid_layout_block, layouts, as.integer(index), as.double(first), as.double(last))
}

# src/backed.c: an expression matrix held outside R's memory, read a block
# at a time (R/backed-matrix.R; a block is list(index, pointers, values,
# by_rows, rows, col0): compressed arrays whose major lines are its columns,
# the matrix's columns col0 .. (0-based), or its rows (`by_rows`), and the
# 1-based source rows of its rows). A tally counts each row's stored values
# and their extent; .native_backed_counted() returns list(count, low, high,
# whole, c(seen, NaN, NA, +Inf, -Inf, zeros)). A prefix tally counts each
# output gene's values below each prefix level (`genes`: each block row's
# 0-based output gene or -1, `new_row`: each column's 0-based output row or
# -1). A target holds the gene-major arrays of the output genes reaching into
# positions low .. high - 1 (in memory, or in the two scratch files `paths`),
# placed gene by gene (.native_backed_place(), then .native_backed_finish(),
# which sorts each gene by row and returns its prefix counts), sliced into
# chunks, and released.
.native_backed_tally <- function(n_rows) {
  .Call(C_cellucid_backed_tally, as.double(n_rows))
}
.native_backed_count <- function(tally, block) {
  invisible(.Call(C_cellucid_backed_count, tally, block$index, block$pointers, block$values, block$by_rows,
                  as.integer(block$rows - 1L), as.double(block$col0)))
}
.native_backed_counted <- function(tally) {
  .Call(C_cellucid_backed_counted, tally)
}
.native_backed_prefix_tally <- function(n_genes, levels) {
  .Call(C_cellucid_backed_prefix_tally, as.double(n_genes), as.double(levels))
}
.native_backed_prefix_count <- function(tally, block, genes, new_row) {
  invisible(.Call(C_cellucid_backed_prefix_count, tally, block$index, block$pointers, block$values, block$by_rows,
                  genes, as.double(block$col0), new_row))
}
.native_backed_prefix_counted <- function(tally) {
  .Call(C_cellucid_backed_prefix_counted, tally)
}
.native_backed_target <- function(pointers, low, high, n_cells, index_size, dtype, paths = character(0)) {
  .Call(C_cellucid_backed_target, as.double(pointers), as.double(low), as.double(high), as.double(n_cells),
        as.integer(index_size), dtype, enc2native(paths))
}
.native_backed_target_genes <- function(target) {
  .Call(C_cellucid_backed_target_genes, target)
}
.native_backed_place <- function(target, first_gene, last_gene, block, genes, new_row, threads = 1L) {
  invisible(.Call(C_cellucid_backed_place, target, as.double(first_gene), as.double(last_gene), block$index,
                  block$pointers, block$values, block$by_rows, genes, as.double(block$col0), new_row,
                  as.integer(threads)))
}
.native_backed_finish <- function(target, first_gene, last_gene, levels = NULL, threads = 1L) {
  .Call(C_cellucid_backed_finish, target, as.double(first_gene), as.double(last_gene),
        if (is.null(levels)) NULL else as.double(levels), as.integer(threads))
}
.native_backed_slice <- function(target, part, first, count, total) {
  .Call(C_cellucid_backed_slice, target, as.integer(part), as.double(first), as.double(count), as.double(total))
}
.native_backed_release <- function(target) {
  invisible(.Call(C_cellucid_backed_release, target))
}

# src/subsample.c: the subsampling specification (R/subsample.R). Positions
# are 0-based doubles both ways (a dataset holds up to 2^32 - 1 cells).
.native_subsample_rank <- function(seed, positions) {
  .Call(C_cellucid_subsample_rank, as.double(seed), as.double(positions))
}
.native_subsample_uniform <- function(n_obs, k, seed) {
  .Call(C_cellucid_subsample_uniform, as.double(n_obs), as.double(k), as.double(seed))
}
.native_subsample_blocks <- function(n_obs, k, seed, block_size) {
  .Call(C_cellucid_subsample_blocks, as.double(n_obs), as.double(k), as.double(seed), as.double(block_size))
}
.native_subsample_split <- function(strata, n_strata, k, seed, allocation, minimum) {
  .Call(C_cellucid_subsample_split, as.double(strata), as.double(n_strata), as.double(k), as.double(seed),
        as.character(allocation), as.double(minimum))
}
.native_subsample_boxes <- function(coordinates, dimensions, grid_size) {
  .Call(C_cellucid_subsample_boxes, as.double(coordinates), as.integer(dimensions), as.double(grid_size))
}
.native_subsample_digest <- function(n_obs, kept) {
  .Call(C_cellucid_subsample_digest, as.double(n_obs), if (is.null(kept)) NULL else as.double(kept))
}
.native_subsample_encode <- function(kept) {
  .Call(C_cellucid_subsample_encode, as.double(kept))
}
.native_subsample_decode <- function(bytes, n_obs) {
  .Call(C_cellucid_subsample_decode, bytes, as.double(n_obs))
}

# src/number_text.c: each number of a double or integer vector as
# JavaScript's Number::toString (JSON.stringify) writes it, found in exact
# integer arithmetic: the fewest digits that read back as the number, the
# nearest, the even one on a tie ("0.1", "1e+21", "1.5e-7", "5"). Every one
# must be finite.
.native_number_text <- function(numbers) {
  .Call(C_cellucid_number_text, numbers)
}

# src/priority.c: each gene's stored values in the cells before each prefix
# level (R/priority.R). `matrix` is a dgCMatrix, genes x cells
# (`cells_by_column`, `map` each row's 0-based output gene, -1 for none) or
# cells x genes. `cells` takes a genes x cells matrix's columns in that order
# (0-based), `new_row` renumbers a cells x genes matrix's rows (0-based).
.native_prefix_counts <- function(matrix, levels, n_genes, cells_by_column, map = integer(0),
                                  cells = integer(0), new_row = integer(0)) {
  .Call(C_cellucid_prefix_counts, matrix@p, matrix@i, as.double(levels), as.double(n_genes),
        cells_by_column, as.integer(map), as.integer(cells), as.integer(new_row))
}

# src/file_version.c: list(size, etag) of the regular file at `path`, read
# from the file opened (the validator .file_version() states), or NULL when
# it cannot be opened as one.
.native_file_version <- function(path) {
  .Call(C_cellucid_file_version, as.character(path))
}

# src/file_version.c: list(size, etag, bytes) of the regular file at `path`:
# its version and `length` bytes from 0-based `offset`, read from the one file
# opened (fewer bytes when it ended first), or NULL when it is not a readable
# regular file.
.native_file_range <- function(path, offset, length) {
  .Call(C_cellucid_file_range, as.character(path), as.double(offset), as.double(length))
}

# src/file_access.c: the file `written`, about to take the place of `old`, gets
# its permissions and its group; whether they could be set.
.native_keep_access <- function(old, written) {
  .Call(C_cellucid_keep_access, enc2native(old), enc2native(written))
}

# src/process.c: whether process `pid` runs on this machine (never signaled).
.native_process_alive <- function(pid) {
  .Call(C_cellucid_process_alive, as.double(pid))
}

# src/listener.c: TCP_NODELAY on this process's listening socket on `port`, so
# the connections it accepts send each write at once. Whether it was set
# already; NA where no such socket was found (always on Windows).
.native_listener_nodelay <- function(port) {
  .Call(C_cellucid_listener_nodelay, as.integer(port))
}

# src/stdio.c: the bytes standard input holds now, waiting at most `timeout`
# seconds for some: NULL when none came, raw(0) at the end of the input
# (cellucid_mcp(), R/mcp.R).
.native_stdin_read <- function(timeout) {
  .Call(C_cellucid_stdin_read, as.double(timeout))
}

# src/stdio.c: whether standard input is a Windows console.
.native_stdin_console <- function() {
  .Call(C_cellucid_stdin_console)
}

# src/stdio.c: write `bytes` to standard output by its descriptor, past R's
# console and any sink(); FALSE when it is closed.
.native_stdout_write <- function(bytes) {
  .Call(C_cellucid_stdout_write, bytes)
}

# The physical memory of this machine in bytes, NA where the system does not
# say (src/process.c); .usable_memory_bytes() is what sizes are taken from.
.native_physical_memory <- function() {
  .Call(C_cellucid_physical_memory)
}

# Where Linux mounts the cgroup trees, and where a process's own cgroups are
# named.
.cgroup_root <- "/sys/fs/cgroup"
.proc_cgroup <- "/proc/self/cgroup"

# A process in a Slurm job or a container may use less than the machine has:
# some of its cores (an affinity mask), a share of their time (a cgroup CPU
# quota) and a part of its memory (a cgroup memory limit, which the kernel
# enforces by killing the process). Every size taken from the machine starts
# from what the process may use: .usable_memory_bytes() and .usable_cores(),
# read as cellucid-python's usable_memory_bytes() and usable_cpu_count()
# (_scratch.py) read them. Each reader below is a parser of text or a walk of
# a given folder, so the tests hand them a cgroup tree of their own.

# The bytes a cgroup memory limit file allows (memory.max of cgroup v2,
# memory.limit_in_bytes of v1), or NA for no limit ("max"; in v1 the largest
# multiple of the page size below 2^63, so anything from 2^62 up) or text this
# does not read.
.cgroup_memory_limit <- function(text) {
  value <- trimws(paste(text, collapse = ""))
  if (!grepl("^[0-9]+$", value)) return(NA_real_)
  limit <- as.numeric(value)
  if (limit > 0 && limit < 2^62) limit else NA_real_
}

# The CPUs a cgroup CPU quota allows: `quota` of CPU time every `period` (the
# two fields of v2's cpu.max; v1's cpu.cfs_quota_us and cpu.cfs_period_us),
# rounded up and at least 1; NA for no quota ("max" in v2, -1 in v1) or text
# this does not read.
.cgroup_cpu_limit <- function(quota, period) {
  quota <- trimws(paste(quota, collapse = ""))
  period <- trimws(paste(period, collapse = ""))
  if (!grepl("^[0-9]+$", quota) || !grepl("^[0-9]+$", period) || as.numeric(period) == 0) return(NA_integer_)
  as.integer(max(1, ceiling(as.numeric(quota) / as.numeric(period))))
}

# The folders of the cgroups `controller` ("memory", "cpu") limits this
# process by, its own and every one above it up to `root`: from the lines of
# /proc/self/cgroup (`cgroups`), the unified tree of cgroup v2 ("0::/path") and
# the controller's own tree in v1 ("4:cpu,cpuacct:/path", under
# root/cpu,cpuacct or root/cpu). A container sees its own cgroup at `root`
# itself (a path of its own outside it is skipped, its ancestors read).
.cgroup_folders <- function(cgroups, root, controller) {
  folders <- character(0)
  for (line in cgroups) {
    fields <- regmatches(line, regexec("^[^:]*:([^:]*):(.*)$", line))[[1L]]
    if (length(fields) != 3L) next
    controllers <- fields[[2L]]
    if (identical(controllers, "")) {
      bases <- root
    } else if (controller %in% strsplit(controllers, ",", fixed = TRUE)[[1L]]) {
      bases <- file.path(root, c(controllers, controller))
    } else {
      next
    }
    parts <- strsplit(fields[[3L]], "/", fixed = TRUE)[[1L]]
    parts <- parts[nzchar(parts)]
    # A cgroup outside this namespace's tree: only its root is read.
    if (".." %in% parts) parts <- character(0)
    for (base in bases) {
      for (depth in rev(seq.int(0L, length(parts)))) {
        folders <- c(folders, do.call(file.path, as.list(c(base, parts[seq_len(depth)]))))
      }
    }
  }
  folders
}

# The text of a file, NULL where it cannot be read.
.read_text <- function(path) {
  if (!file.exists(path)) return(NULL)
  # A file that cannot be opened is a warning before it is the error.
  suppressWarnings(tryCatch(readLines(path, warn = FALSE), error = function(e) NULL))
}

# The smallest memory limit on this process's cgroups and their ancestors
# (.cgroup_folders()), NA where none is set.
.cgroup_memory_bytes <- function(cgroups, root) {
  limits <- NA_real_
  for (folder in .cgroup_folders(cgroups, root, "memory")) {
    for (name in c("memory.max", "memory.limit_in_bytes")) {
      text <- .read_text(file.path(folder, name))
      if (!is.null(text)) limits <- c(limits, .cgroup_memory_limit(text))
    }
  }
  if (all(is.na(limits))) NA_real_ else min(limits, na.rm = TRUE)
}

# The fewest CPUs a quota on this process's cgroups and their ancestors
# allows (.cgroup_folders()), NA where none is set.
.cgroup_cpus <- function(cgroups, root) {
  limits <- NA_integer_
  for (folder in .cgroup_folders(cgroups, root, "cpu")) {
    both <- .read_text(file.path(folder, "cpu.max"))
    if (!is.null(both)) {
      fields <- strsplit(trimws(paste(both, collapse = "")), "[[:space:]]+")[[1L]]
      limits <- c(limits, if (length(fields) == 2L) .cgroup_cpu_limit(fields[[1L]], fields[[2L]]) else NA_integer_)
    }
    quota <- .read_text(file.path(folder, "cpu.cfs_quota_us"))
    period <- .read_text(file.path(folder, "cpu.cfs_period_us"))
    if (!is.null(quota) && !is.null(period)) limits <- c(limits, .cgroup_cpu_limit(quota, period))
  }
  if (all(is.na(limits))) NA_integer_ else as.integer(min(limits, na.rm = TRUE))
}

# The lines of /proc/self/cgroup on Linux; none elsewhere or where it cannot
# be read.
.process_cgroups <- function() {
  if (!identical(Sys.info()[["sysname"]], "Linux")) return(character(0))
  lines <- .read_text(.proc_cgroup)
  if (is.null(lines)) character(0) else lines
}

# The memory this process may use, in bytes, every size taken from memory
# starts from (a served store's cache, a placing pass of a backed matrix): the
# machine's physical memory, or less where a cgroup on the process or above it
# limits it (a Slurm job's --mem, a container's --memory; Linux, cgroup v1 and
# v2); 8 GiB where neither is known (the device the web app takes a browser
# that reports nothing to be).
.usable_memory_bytes <- function(cgroups = .process_cgroups(), root = .cgroup_root) {
  machine <- .native_physical_memory()
  if (is.na(machine) || machine <= 0) machine <- NA_real_
  sizes <- c(machine, .cgroup_memory_bytes(cgroups, root))
  if (all(is.na(sizes))) 8 * 2^30 else min(sizes, na.rm = TRUE)
}

# The threads the package's native work runs on (compressing a store's
# chunks, laying out and placing an expression matrix): one for each core
# this process may use. A process confined to some of the machine's cores (a
# Slurm job's cpuset, a container's, taskset) or to a share of their time (a
# cgroup CPU quota, a container's --cpus) that started a thread for every core
# would run many threads a core, each holding its own buffers; so on Linux
# the cores are the process's affinity (`Cpus_allowed_list` in `status`,
# /proc/self/status), elsewhere every core (detectCores(): macOS and Windows
# confine no process to some cores by default); at most the CPUs a cgroup
# quota allows (.cgroup_cpus()); at most getOption("mc.cores") where it is
# set (parallel sets it from MC_CORES); and at most two under R CMD check, as
# CRAN's policy asks of a check (_R_CHECK_LIMIT_CORES_).
.usable_cores <- function(status = "/proc/self/status", cgroups = .process_cgroups(), root = .cgroup_root) {
  lines <- .read_text(status)
  threads <- .allowed_cores(if (is.null(lines)) character(0) else lines)
  if (is.na(threads)) threads <- suppressWarnings(parallel::detectCores())
  if (!is.numeric(threads) || length(threads) != 1L || is.na(threads) || threads < 1) threads <- 1L
  quota <- .cgroup_cpus(cgroups, root)
  if (!is.na(quota)) threads <- min(threads, quota)
  chosen <- suppressWarnings(as.integer(getOption("mc.cores", NA_integer_))[1L])
  if (!is.na(chosen) && chosen >= 1L) threads <- min(threads, chosen)
  limit <- Sys.getenv("_R_CHECK_LIMIT_CORES_", "")
  if (nzchar(limit) && !identical(tolower(limit), "false")) threads <- min(threads, 2L)
  as.integer(threads)
}

# The number of cores a Linux `status` file's lines allow the process
# (`Cpus_allowed_list:\t0-3,8,10-11`: 7), or NA where they hold no such list
# or one this does not read.
.allowed_cores <- function(lines) {
  line <- grep("^Cpus_allowed_list:", lines, value = TRUE)
  if (length(line) != 1L) return(NA_integer_)
  ranges <- strsplit(trimws(sub("^Cpus_allowed_list:", "", line)), ",", fixed = TRUE)[[1L]]
  if (length(ranges) == 0L || !all(grepl("^[0-9]+(-[0-9]+)?$", ranges))) return(NA_integer_)
  ends <- lapply(strsplit(ranges, "-", fixed = TRUE), as.numeric)
  count <- sum(vapply(ends, function(end) end[length(end)] - end[1L] + 1, numeric(1)))
  if (!is.finite(count) || count < 1) NA_integer_ else as.integer(count)
}
