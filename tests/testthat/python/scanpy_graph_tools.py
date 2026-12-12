"""Scanpy's graph tools on a store cellucid_prepare() wrote, and the same
record written by cellucid-python's prepare().

    python scanpy_graph_tools.py STORE RECORD_JSON

Reads STORE with anndata and runs ``tl.umap``, ``tl.diffmap`` and
``Neighbors`` on its graph, which they read through ``uns['neighbors']``.
Then writes the store's cells, embeddings and graph with ``prepare()``,
given RECORD_JSON (the record R was given) as ``neighbors=``, and compares
the two ``uns['neighbors']`` value for value and type for type. Prints "ok"
and exits 0 when all of it holds.
"""

import json
import sys
import tempfile
import warnings
from pathlib import Path

warnings.simplefilter("ignore")

import anndata  # noqa: E402
import numpy as np  # noqa: E402
import scanpy as sc  # noqa: E402

import cellucid  # noqa: E402


def leaves(value, path=""):
    """Every leaf of a record by its path: the kind of its dtype and its values."""
    if isinstance(value, dict):
        return {key: item for name, child in value.items() for key, item in leaves(child, f"{path}/{name}").items()}
    array = np.asarray(value)
    kind = "text" if array.dtype.kind in "OUS" else array.dtype.kind + str(array.dtype.itemsize)
    return {path: (kind, array.shape, array.tolist())}


store, record_path = sys.argv[1], sys.argv[2]
stored = anndata.read_zarr(store)
written = stored.copy()
said = {}
sc.tl.umap(written, random_state=0)
said["umap"] = list(written.obsm["X_umap"].shape)
sc.tl.diffmap(written)
said["diffmap"] = written.obsm["X_diffmap"].shape[0]
said["neighbors"] = list(sc.Neighbors(written).connectivities.shape)

record = json.loads(Path(record_path).read_text(encoding="utf-8"))
with tempfile.TemporaryDirectory() as folder:
    again = anndata.read_zarr(
        cellucid.prepare(
            Path(folder) / "python.zarr", format="zarr", dataset_id="python", dataset_name="Python",
            embeddings={key: np.asarray(value) for key, value in stored.obsm.items()},
            connectivities=stored.obsp["connectivities"], neighbors=record,
        )
    )
    python, r = leaves(dict(again.uns["neighbors"])), leaves(dict(stored.uns["neighbors"]))
if python != r:
    print(json.dumps({"python": python, "r": r}, default=str))
    sys.exit(1)
expected = {"umap": [stored.n_obs, 2], "diffmap": stored.n_obs, "neighbors": [stored.n_obs, stored.n_obs]}
if said != expected:
    print(json.dumps(said))
    sys.exit(1)
print("ok")
