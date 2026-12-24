# What a modality measures, told by its name: genes, surface proteins or
# hashtags; and which tables of an object are a feature space of their own.
#
# A name is read by its words, in any case and however they are joined
# (Antibody Capture, protein_expression, ADT.integrated): MuData's rna and
# prot, 10x's feature types, Seurat's RNA, SCT, ADT and HTO, totalVI's arrays.
# A name none of whose words is known measures something else (atac), and is
# NULL.
#
# The web app (assets/js/data/modality-roles.js) and cellucid-python
# (cellucid/_modality_roles.py) hold the same rule;
# tests/testthat/fixtures/modality_roles.json is the cases the three run.

# The words that say what a modality measures, by role; hashtags first: a hashtag is read by an antibody too.
.role_words <- list(
  hashtags = c("hto", "htos", "hashtag", "hashtags", "hashing", "multiplexing"),
  proteins = c("prot", "protein", "proteins", "adt", "adts", "antibody", "antibodies", "ab", "cite", "citeseq"),
  genes = c("rna", "gex", "gene", "genes", "sct")
)

# The words of a table that is made from measured values, not of them: a layout, a latent space, a model's own estimate.
.made_words <- c("pca", "apca", "umap", "tsne", "wnn", "totalvi", "latent", "harmony", "lsi", "svd", "scvi", "denoised", "foreground", "background")

# The name the genes of an object of one feature space go by beside a table of proteins or hashtags, as MuData names them.
.genes_modality <- "rna"

# The name such a table goes by as a modality, by its role: MuData's prot, and hto.
.table_modalities <- c(proteins = "prot", hashtags = "hto")

.words_of <- function(name) {
  words <- strsplit(tolower(name), "[^a-z0-9]+")[[1L]]
  words[nzchar(words)]
}

# What the modality `name` measures, or NULL for something else.
.modality_role <- function(name) {
  if (!.is_json_string(name)) return(NULL)
  words <- .words_of(name)
  for (role in names(.role_words)) if (any(words %in% .role_words[[role]])) return(role)
  NULL
}

# What the values of an obsm table named `key` are measurements of: proteins
# or hashtags; NULL for any other table (a layout, scores, a model's estimate
# of the proteins).
.table_role <- function(key) {
  if (any(.words_of(key) %in% .made_words)) return(NULL)
  role <- .modality_role(key)
  if (identical(role, "genes")) NULL else role
}
