"""Compute support from original CSR counts using bounded reads, with selection already applied."""

import numpy as np
import zipfile
from contextlib import ExitStack


def component(stack, z, name, size):
    f = stack.enter_context(z.open(name + ".npy"))
    assert np.lib.format.read_magic(f) == (1, 0)
    shape, fortran, dtype = np.lib.format.read_array_header_1_0(f)
    assert shape == (size,) and not fortran
    return lambda n: np.frombuffer(f.read(n * dtype.itemsize), dtype=dtype, count=n)


def count_depth(s, u, codes, mapping):
    path = s.S8 / u["matrix"]
    a, b = int(u["a"]), int(u["b"])
    active = codes > 0
    source = np.array(s.RAW["source_index"][a:b][active], dtype=np.int64)
    total = s.RAW["total"][a:b][active]
    with np.load(path, allow_pickle=False) as z:
        assert z["format"] == b"csr" and len(mapping) == z["shape"][1]
        ptr = z["indptr"].astype("i8")
    assert len(source) == len(set(source)) and 0 <= source.min() <= source.max() < len(ptr) - 1
    assert (ptr[source + 1] > ptr[source]).all() and ptr[0] == 0
    passed = mapping >= 0
    depth = np.zeros(len(source), "i8")
    with ExitStack() as stack:
        z = stack.enter_context(zipfile.ZipFile(path))
        columns = component(stack, z, "indices", int(ptr[-1]))
        values = component(stack, z, "data", int(ptr[-1]))
        offset = 0
        for start in range(0, len(ptr) - 1, 256):
            end = min(start + 256, len(ptr) - 1)
            size = int(ptr[end]) - offset
            idx = columns(size)
            raw = values(size)
            keep = (source >= start) & (source < end)
            # Only named cells belonging to an included donor and arm.
            sel = source[keep]
            if len(sel):
                col = np.cumsum(passed[idx] * raw, dtype="i8")
                full = np.cumsum(raw, dtype="i8")
                hi = ptr[sel + 1] - offset - 1
                lo = ptr[sel] - offset - 1
                assert (raw >= 0).all() and np.array_equal(raw, np.rint(raw))
                assert np.array_equal(full[hi] - np.where(lo >= 0, full[lo], 0), total[keep])
                depth[keep] = col[hi] - np.where(lo >= 0, col[lo], 0)
                del col, full
            offset += size
    assert (depth > 0).all()
    return codes[active], depth
