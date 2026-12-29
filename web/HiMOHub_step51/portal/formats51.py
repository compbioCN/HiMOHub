"""Read just the expression matrix and identifiers, in a resource-limited worker.

The path must be the worker's own private upload. An optional client filename
selects the parser only. Archives are streamed, never extracted on the server.
"""

from dataclasses import dataclass
import gzip
import math
import os
from pathlib import Path
import stat
import struct
import zipfile

os.environ["HDF5_PLUGIN_PRELOAD"] = "::"
import h5py
import numpy as np
import scipy.sparse as sp

MAX_BYTES = 128 * 1024**2
MAX_CELLS = 20_000
MAX_GENES = 80_000
MAX_NNZ = 30_000_000
MAX_MTX = 512 * 1024**2
MAX_LABEL = 256
MAX_COUNT = 2**24  # Preserve exact integer representation after conversion to float32.


class FormatError(ValueError):
    """Safe to display to the uploader. Never include file contents or paths."""


@dataclass
class Query:
    X: sp.csr_matrix
    genes: list[str]
    cells: list[str]
    scale: str
    format: str
    source: str


def require(condition, message="Check matrix dimensions, identifiers and sparse indices."):
    if not condition:
        raise FormatError(message)


def label(value):
    if isinstance(value, bytes):
        value = value.decode("utf-8")
    require(
        isinstance(value, str)
        and 0 < len(value.encode("utf-8")) <= MAX_LABEL
        and value.isprintable(),
        "Use printable UTF-8 identifiers up to 256 bytes.",
    )
    value = value.strip()
    require(value, "Identifiers must be nonempty.")
    return value


def dimensions(n, m, nnz=0):
    require(0 < n <= MAX_CELLS and 0 < m <= MAX_GENES, "Use 1–20,000 cells and 1–80,000 features.")
    require(0 <= nnz <= MAX_NNZ, "Use at most 30 million stored values or dense elements.")


def validate_values(data, counts_only):
    require(
        np.isfinite(data).all() and data.min() >= 0 and data.max() <= MAX_COUNT,
        "Supply finite, nonnegative RNA expression. Scaled residuals are unsupported.",
    )
    if data.dtype.kind in "iu" or np.equal(data, np.floor(data)).all():
        return "counts"
    require(not counts_only, "Supply integer values for raw counts.")
    require(data.max() <= 9.212, "Use raw counts or natural log1p of counts per 10,000.")
    return "lognorm"


def finish(x, genes, cells, scale, kind, source, types=None):
    require(len(set(cells)) == len(cells), "Use unique cell identifiers.")
    if types is not None:
        require(len(types) == len(genes))
        keep = np.array([s == "Gene Expression" for s in types])
        require(keep.any(), "Include Gene Expression features.")
        if not keep.all():
            x = x[:, keep]
            genes = [g for g, k in zip(genes, keep) if k]
    x.eliminate_zeros()
    require(x.nnz > 0, "The RNA matrix contains no positive values.")
    require(x.data.max() <= MAX_COUNT, "Counts exceed the supported range.")
    if scale == "lognorm":
        # Subsets of genes can retain less than 10,000 counts after inverse transform.
        require(
            x.data.max() <= 9.212 and np.max(x.expm1().sum(axis=1)) <= 10_100,
            "Use raw counts or natural log1p of counts per 10,000.",
        )
    return Query(x, genes, cells, scale, kind, source)


# HDF5 readers. Resolve one link at a time and reject indirection before any read.
def inspect_h5(root):
    stack = [(root, 0)]
    seen = set()
    remaining = 8192
    while stack:
        group, depth = stack.pop()
        address = h5py.h5o.get_info(group.id).addr
        if address in seen:
            continue
        seen.add(address)
        remaining -= len(group)
        require(remaining >= 0 and depth <= 24, "Simplify the HDF5 object before uploading.")
        for name in group:
            require(isinstance(name, str) and "/" not in name and len(name) <= 512)
            require(
                isinstance(group.get(name, getlink=True), h5py.HardLink),
                "Use a self-contained HDF5 file without soft or external links.",
            )
            obj = group[name]
            if isinstance(obj, h5py.Group):
                stack.append((obj, depth + 1))
            else:
                require(isinstance(obj, h5py.Dataset))
                plist = obj.id.get_create_plist()
                require(
                    not obj.is_virtual and not plist.get_external_count(),
                    "Virtual datasets and external storage are unsupported.",
                )
                require(
                    all(
                        plist.get_filter(i)[0] in (1, 2, 3, 32000)
                        for i in range(plist.get_nfilters())
                    ),
                    "Save HDF5 with standard gzip, LZF or no compression.",
                )
                if obj.chunks is not None:
                    require(
                        math.prod(obj.chunks) * obj.dtype.itemsize <= 32 * 1024**2,
                        "Use HDF5 chunks of at most 32 MiB.",
                    )


def text_attribute(obj, key, default):
    if key not in obj.attrs:
        return default
    attr = obj.attrs.get_id(key)
    require(
        attr.shape == ()
        and h5py.check_string_dtype(attr.dtype) is not None
        and attr.dtype.itemsize <= 256
    )
    result = label(obj.attrs[key])
    require(result not in (".", "..") and "/" not in result and "\\" not in result)
    return result


def check_shape(obj, key, expected):
    if key in obj.attrs:
        attr = obj.attrs.get_id(key)
        require(attr.shape == (2,) and attr.dtype.kind in "iu")
        require(tuple(obj.attrs[key]) == expected)


def numeric(ds, shape, integer=False):
    require(
        isinstance(ds, h5py.Dataset)
        and ds.shape == shape
        and ds.dtype.kind in ("iu" if integer else "iuf")
        and ds.dtype.itemsize <= 8
    )
    return ds[...]


def strings(ds, limit):
    if isinstance(ds, h5py.Group):
        cats = strings_dataset(ds["categories"], limit)
        codes = ds["codes"]
        require(isinstance(codes, h5py.Dataset) and codes.ndim == 1 and 0 < len(codes) <= limit)
        ix = numeric(codes, (len(codes),), True)
        require(ix.min() >= 0 and ix.max() < len(cats))
        return [cats[i] for i in ix]
    return strings_dataset(ds, limit)


def strings_dataset(ds, limit):
    require(
        isinstance(ds, h5py.Dataset) and ds.ndim == 1 and 0 < len(ds) <= limit,
        "Use 1–20,000 cells and 1–80,000 features.",
    )
    require(
        h5py.check_string_dtype(ds.dtype) is not None and ds.dtype.itemsize <= MAX_LABEL,
        "Use UTF-8 gene symbols and cell names.",
    )
    # Fixed-size output buffers bound Python-side allocation even for variable-length strings.
    names = ds.astype(f"S{MAX_LABEL + 1}")
    return [label(s) for start in range(0, len(ds), 1024) for s in names[start : start + 1024]]


def matrix(obj, n, m, counts_only, csc=False):
    dimensions(n, m)
    if isinstance(obj, h5py.Dataset):
        dimensions(n, m, n * m)
        a = numeric(obj, (n, m))
        scale = validate_values(a, counts_only)
        return sp.csr_matrix(a, dtype=np.float32), scale
    data = obj["data"]
    require(isinstance(data, h5py.Dataset) and data.ndim == 1)
    size = len(data)
    dimensions(n, m, size)
    require(size > 0, "The matrix is empty.")
    major, minor = (m, n) if csc else (n, m)
    ptr = numeric(obj["indptr"], (major + 1,), True)
    require(ptr[0] == 0 and ptr[-1] == size and (ptr[1:] >= ptr[:-1]).all())
    idx = numeric(obj["indices"], (size,), True)
    require(idx.min() >= 0 and idx.max() < minor)
    idx = idx.astype("int32", copy=False)
    values = numeric(data, (size,))
    scale = validate_values(values, counts_only)
    cls = sp.csc_matrix if csc else sp.csr_matrix
    x = cls((values.astype("float32", copy=False), idx, ptr.astype("int32")), shape=(n, m))
    x.sort_indices()
    require(x.has_canonical_format, "Combine repeated matrix coordinates before upload.")
    return x.tocsr(), scale


def read_h5ad(h):
    require("layers" not in h or isinstance(h["layers"], h5py.Group))
    if "layers" in h and "counts" in h["layers"]:
        obj, var, source = h["layers/counts"], h["var"], "layers/counts"
    elif "X" in h:
        obj, var, source = h["X"], h["var"], "X"
    else:
        obj, var, source = h["raw/X"], h["raw/var"], "raw/X"
    obs = h["obs"]
    require(isinstance(obs, h5py.Group) and isinstance(var, h5py.Group))
    cells = strings(obs[text_attribute(obs, "_index", "_index")], MAX_CELLS)
    symbols = ("gene_symbols", "gene_symbol", "feature_name", "symbol", "gene_name")
    gene_key = next((k for k in symbols if k in var), text_attribute(var, "_index", "_index"))
    genes = strings(var[gene_key], MAX_GENES)
    n, m = len(cells), len(genes)
    check_shape(obj, "shape", (n, m))
    enc = text_attribute(obj, "encoding-type", "array" if isinstance(obj, h5py.Dataset) else "")
    require(
        enc in (("array",) if isinstance(obj, h5py.Dataset) else ("csr_matrix", "csc_matrix")),
        "Save H5AD expression as a dense, CSR or CSC matrix.",
    )
    x, scale = matrix(obj, n, m, source == "layers/counts", enc == "csc_matrix")
    return finish(x, genes, cells, scale, "h5ad", source)


def read_seurat(h):
    require("assays/RNA" in h, "Provide an h5Seurat RNA assay or convert the object locally.")
    assay = h["assays/RNA"]
    require(isinstance(assay, h5py.Group))
    cells = strings(h["cell.names"], MAX_CELLS)
    genes = strings(assay["features"], MAX_GENES)
    key = "counts" if "counts" in assay else "data"
    obj = assay[key]
    check_shape(obj, "dims", (len(genes), len(cells)))
    # R CSC (features × cells) is CSR (cells × features) in the same storage order.
    x, scale = matrix(obj, len(cells), len(genes), key == "counts")
    return finish(x, genes, cells, scale, "h5seurat", "assays/RNA/" + key)


def read_10x(h):
    require("matrix/features/name" in h, "Supply a 10x v3 or newer feature-barcode H5.")
    g = h["matrix"]
    cells = strings(g["barcodes"], MAX_CELLS)
    genes = strings(g["features/name"], MAX_GENES)
    types = (
        strings(g["features/feature_type"], MAX_GENES) if "feature_type" in g["features"] else None
    )
    require(tuple(numeric(g["shape"], (2,), True)) == (len(genes), len(cells)))
    x, scale = matrix(g, len(cells), len(genes), True)
    return finish(x, genes, cells, scale, "10x_h5", "matrix", types)


# 10x MTX ZIP. Only accept one folder of expression files, and bound both
# compressed and uncompressed members even when wrapping .gz files.
ZIP_HINT = "Zip matrix.mtx, features.tsv (or genes.tsv) and barcodes.tsv together. Optional .gz is supported."


def inspect_zip(fp):
    # Bound the directory before ZipFile builds ZipInfo objects from untrusted bytes.
    fp.seek(-22, os.SEEK_END)
    end = fp.tell()
    marker, disk, first, n, total, size, offset, comment = struct.unpack("<4s4H2LH", fp.read(22))
    require(
        marker == b"PK\x05\x06"
        and disk == first == comment == 0
        and 3 <= n == total <= 12
        and size <= 65536
        and size + offset == end,
        ZIP_HINT,
    )
    fp.seek(end - 20)
    require(fp.read(4) != b"PK\x06\x07", ZIP_HINT)
    fp.seek(0)


def members(z):
    found, parents = {}, set()
    require(3 <= len(z.infolist()) <= 12, ZIP_HINT)
    for info in z.infolist():
        name = info.filename
        parts = name.rstrip("/").split("/")
        require(
            name == info.orig_filename
            and len(name) <= 512
            and len(parts) <= 6
            and all(part not in ("", ".", "..") for part in parts)
            and ":" not in name
            and "\\" not in name
            and name.isprintable(),
            ZIP_HINT,
        )
        mode = stat.S_IFMT(info.external_attr >> 16)
        require(
            mode in (0, stat.S_IFDIR if info.is_dir() else stat.S_IFREG)
            and not info.flag_bits & 1
            and info.compress_type in (0, 8),
            ZIP_HINT,
        )
        if info.is_dir():
            require(not info.file_size, ZIP_HINT)
            continue
        key = parts[-1].removesuffix(".gz")
        if key == "genes.tsv":
            key = "features.tsv"
        require(
            key in {"matrix.mtx", "features.tsv", "barcodes.tsv"} and key not in found, ZIP_HINT
        )
        require(0 < info.file_size <= MAX_MTX, ZIP_HINT)
        parents.add(tuple(parts[:-1]))
        found[key] = info
    require(len(parents) == 1 and len(found) == 3, ZIP_HINT)
    return found


def lines(z, info, budget):
    with z.open(info, "r") as raw:
        with gzip.GzipFile(fileobj=raw) if info.filename.endswith(".gz") else raw as f:
            while True:
                line = f.readline(4097)
                if not line:
                    return
                budget -= len(line)
                require(
                    budget >= 0 and len(line) <= 4096,
                    "The expanded 10x file or a line is too large.",
                )
                yield line.rstrip(b"\r\n")


def coordinates(stream, n, m):
    header = next(stream).lower().split()
    require(
        header
        in (
            [b"%%matrixmarket", b"matrix", b"coordinate", field, b"general"]
            for field in (b"integer", b"real")
        ),
        "Use Matrix Market coordinate integer or real general.",
    )
    for line in stream:
        if not line.startswith(b"%"):
            break
    rows, cols, nnz = map(int, line.split())
    dimensions(cols, rows, nnz)
    require(
        rows == m and cols == n and nnz > 0,
        "Match feature rows and barcode columns to the MTX dimensions.",
    )
    ridx, cidx = np.empty(nnz, "int32"), np.empty(nnz, "int32")
    values = np.empty(nnz, "float32")
    count = 0
    for line in stream:
        if not line:
            continue
        require(count < nnz)
        gene, cell, raw = line.split()
        i, j, v = int(gene), int(cell), float(raw)
        require(1 <= i <= m and 1 <= j <= n)
        require(
            0 <= v <= MAX_COUNT and v.is_integer(), "Use nonnegative integer RNA counts for 10x."
        )
        ridx[count], cidx[count], values[count] = j - 1, i - 1, v
        count += 1
    require(count == nnz)
    x = sp.csr_matrix((values, (ridx, cidx)), shape=(n, m))
    require(x.nnz == nnz, "Combine repeated matrix coordinates before upload.")
    return x


def read_zip(fp):
    inspect_zip(fp)
    with zipfile.ZipFile(fp) as z:
        files = members(z)
        cells, genes, types = [], [], []
        for line in lines(z, files["barcodes.tsv"], 8 * 1024**2):
            require(len(cells) < MAX_CELLS, "Use at most 20,000 barcodes.")
            cells.append(label(line))
        for line in lines(z, files["features.tsv"], 32 * 1024**2):
            require(len(genes) < MAX_GENES, "Use at most 80,000 features.")
            fields = line.split(b"\t")
            require(1 <= len(fields) <= 3, ZIP_HINT)
            genes.append(label(fields[1] if len(fields) > 1 else fields[0]))
            types.append(label(fields[2]) if len(fields) > 2 else "Gene Expression")
        x = coordinates(lines(z, files["matrix.mtx"], MAX_MTX), len(cells), len(genes))
    return finish(x, genes, cells, "counts", "10x_mtx", "matrix.mtx", types)


def read_query(path, filename=None):
    """Read an upload from a server-owned regular file. Return cells × genes."""
    hints = {
        ".zip": ZIP_HINT,
        ".h5": "Check the 10x H5 matrix, features and barcodes.",
        ".h5ad": "Check the H5AD RNA matrix, obs and var identifiers.",
        ".h5seurat": "Check h5Seurat RNA counts or data, features and cell names.",
    }
    ext = Path(filename if filename is not None else path).suffix.lower()
    if ext == ".rds":
        raise FormatError("Convert trusted Seurat RDS files locally with seurat_to_10x.R.")
    require(ext in hints, "Choose H5AD, h5Seurat, 10x H5 or zipped 10x MTX.")
    try:
        fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
        with os.fdopen(fd, "rb") as fp:
            st = os.fstat(fd)
            require(
                stat.S_ISREG(st.st_mode) and 0 < st.st_size <= MAX_BYTES,
                "Choose a nonempty file up to 128 MiB.",
            )
            if ext == ".zip":
                return read_zip(fp)
            require(fp.read(8) == b"\x89HDF\r\n\x1a\n", hints[ext])
            fp.seek(0)
            with h5py.File(fp, "r") as h:
                inspect_h5(h)
                return {".h5ad": read_h5ad, ".h5seurat": read_seurat, ".h5": read_10x}[ext](h)
    except FormatError:
        raise
    except Exception:
        # h5py, zipfile and low-level error messages may contain user identifiers or paths.
        raise FormatError(hints[ext]) from None
