# The help page for cellucid_prepare() is hand-written in
# man/cellucid_prepare.Rd and is the only source for it. Nothing in this
# package is generated: NAMESPACE is hand-written too, because
# useDynLib(cellucid, .registration = TRUE, .fixes = "C_") has no generator
# input anywhere under R/. Edit the .Rd file directly when this signature
# changes; tests/testthat/test-current-contract.R rebuilds the documented
# \usage block into a function and compares it to these formals, so the two
# cannot drift apart.
cellucid_prepare <- function(
    out_path,
    format,
    data = NULL,
    embeddings = NULL,
    dataset_id = NULL,
    dataset_name = NULL,
    obs = NULL,
    obs_colors = NULL,
    var = NULL,
    gene_expression = NULL,
    layers = NULL,
    connectivities = NULL,
    neighbors = NULL,
    spatial = NULL,
    fullres_images = FALSE,
    vector_fields = NULL,
    modalities = NULL,
    gene_identifiers = NULL,
    total_counts = NULL,
    total_counts_over = NULL,
    dataset_description = NULL,
    citation_text = NULL,
    citation_url = NULL,
    source_name = NULL,
    source_url = NULL,
    embedding_defaults = NULL,
    latent_key = NULL,
    obs_keys = NULL,
    var_gene_id_column = NULL,
    vector_field_default = NULL,
    normalize_embeddings = NULL,
    centroid_min_points = NULL,
    modality = NULL,
    priority_seed = 0,
    zarr_format = NULL,
    force = FALSE
) {
  # An argument that was never supplied and an argument supplied with the wrong
  # value are two different mistakes, and only the message tells the caller
  # which one they made. Every required argument is therefore reported here,
  # before any value is inspected. Each `missing()` sits directly in an `if`
  # condition in this body, which is the one place R guarantees it reads the
  # argument's own supplied-ness. Without `data`, the dataset's identity is
  # required too; with it, it defaults to what the object holds
  # (.plan_dataset() names what is still missing). A dataset needs no
  # embedding: the cells come from the first of embeddings, obs,
  # gene_expression and data (.cells_of()).
  absent_required <- character()
  if (missing(out_path)) {
    absent_required <- c(absent_required, "out_path")
  }
  if (missing(format)) {
    absent_required <- c(absent_required, "format")
  }
  if (is.null(data)) {
    if (is.null(dataset_id)) {
      absent_required <- c(absent_required, "dataset_id")
    }
    if (is.null(dataset_name)) {
      absent_required <- c(absent_required, "dataset_name")
    }
  }
  .require_supplied_arguments(absent_required)

  format <- .validate_format(format)
  if (!is.null(priority_seed)) priority_seed <- .subsample_uint32(priority_seed, "priority_seed")
  zarr_format <- .validate_zarr_format(zarr_format)
  force <- .validate_flag(force, "force")
  fullres_images <- .validate_flag(fullres_images, "fullres_images")
  target <- .resolve_output_path(out_path, format = format, force = force)
  target$zarr_format <- zarr_format

  # The cells in their original order: a file prepared from an object read
  # in a stored priority order names every cell as that file did
  # (R/priority.R).
  if (!is.null(data)) data <- .in_original_order(data)
  components <- .dataset_components(data, list(
    embeddings = embeddings,
    dataset_id = dataset_id,
    dataset_name = dataset_name,
    obs = obs,
    obs_colors = obs_colors,
    var = var,
    gene_expression = gene_expression,
    layers = layers,
    connectivities = connectivities,
    neighbors = neighbors,
    spatial = spatial,
    vector_fields = vector_fields,
    modalities = modalities,
    gene_identifiers = gene_identifiers,
    total_counts = total_counts,
    total_counts_over = total_counts_over,
    dataset_description = dataset_description,
    citation_text = citation_text,
    citation_url = citation_url,
    source_name = source_name,
    source_url = source_url,
    embedding_defaults = embedding_defaults,
    latent_key = latent_key,
    obs_keys = obs_keys,
    var_gene_id_column = var_gene_id_column,
    vector_field_default = vector_field_default,
    modality = modality,
    normalize_embeddings = normalize_embeddings,
    centroid_min_points = centroid_min_points
  ))
  .require_not_source(target$path, .backed_sources(components$modalities))
  components[["obs"]] <- .without_positions(components[["obs"]])
  components$priority_seed <- priority_seed
  components$fullres_images <- fullres_images
  plan <- .plan_dataset(components)
  .write_output(target, write = plan$write)
  if (!plan$embedded) {
    .say_note(.note(
      "embeddings", "no-embedding", character(),
      "Written with no embedding: Cellucid opens it with nothing drawn and computes one on request."
    ))
  }
  invisible(target$path)
}
