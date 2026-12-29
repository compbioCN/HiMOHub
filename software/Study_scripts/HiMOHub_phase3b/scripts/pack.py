"""Fast, portable compressed scipy CSR .npz."""

import zipfile, numpy as np


def export(path, M):
    assert M.format == "csr"
    with zipfile.ZipFile(
        path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1, allowZip64=True
    ) as z:
        for key, value in [
            ("indices", M.indices),
            ("indptr", M.indptr),
            ("format", np.array(b"csr")),
            ("shape", np.array(M.shape)),
            ("data", M.data),
        ]:
            with z.open(key + ".npy", "w", force_zip64=True) as f:
                np.lib.format.write_array(f, np.asarray(value), allow_pickle=False)
