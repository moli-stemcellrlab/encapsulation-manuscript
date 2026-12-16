# Smoke check for the pre-preprocessing conda env: AnnData roundtrip, then load_counts() on plain and GEO-prefixed 10x file names.
import os

import anndata as ad
import numpy as np
import scanpy as sc
import scipy.sparse as sp

X = sp.csr_matrix(np.array([[1, 0, 2, 0], [0, 3, 0, 1], [2, 1, 0, 0]], dtype=np.float32))
a = ad.AnnData(X=X)
a.obs_names = [f"cell_{i}" for i in range(3)]
a.var_names = [f"gene_{j}" for j in range(4)]
out = os.path.join(os.environ["CACHE_ROOT"], "smoke_prep.h5ad")
a.write_h5ad(out)
b = sc.read_h5ad(out)
assert b.shape == (3, 4), f"Unexpected shape: {b.shape}"
print("pre-preprocessing Python + AnnData roundtrip OK:", b.shape)

import gzip
import importlib.util
import tempfile
from pathlib import Path

from scipy.io import mmwrite

repo = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("preprocessing", repo / "01_preimplantation" / "01_preprocessing.py")
prep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prep)


def write_10x(d: Path, prefix: str = "") -> None:
    d.mkdir(parents=True, exist_ok=True)
    with gzip.open(d / f"{prefix}matrix.mtx.gz", "wb") as fh:
        mmwrite(fh, X.T.tocoo())
    for name, ids in (("barcodes.tsv.gz", list(a.obs_names)), ("features.tsv.gz", list(a.var_names))):
        with gzip.open(d / f"{prefix}{name}", "wt") as fh:
            fh.write("\n".join(ids) + "\n")


with tempfile.TemporaryDirectory() as tmp:
    plain, geo = Path(tmp, "plain"), Path(tmp, "geo")
    write_10x(plain)
    write_10x(geo, "GSM0000001_pre_hatched_filtered_")
    (geo / "._GSM0000001_pre_hatched_filtered_matrix.mtx.gz").write_bytes(b"")
    p, g = prep.load_counts(plain, "cap"), prep.load_counts(geo, "cap")
    assert (p.X != g.X).nnz == 0 and list(p.obs_names) == list(g.obs_names) and list(p.var_names) == list(g.var_names)
    write_10x(geo, "GSM0000002_pre_hatched_filtered_")
    try:
        prep.load_counts(geo, "cap")
    except FileNotFoundError:
        pass
    else:
        raise AssertionError("two prefixed matrix files should be rejected")
print("pre-preprocessing load_counts reads plain and GEO-prefixed 10x names OK")
