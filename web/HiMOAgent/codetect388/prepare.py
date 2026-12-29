"""Reproduce S362/S374 pair selection. Build only compact group codes and checksums."""

from pathlib import Path
from depth import count_depth
from hashlib import sha256
import argparse, csv, io, mmap, os, sys

for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
sys.path[:0] = [str(D.parent)]
import ileum362, regional374, lineages367
from ileum362 import prepare as s362
from regional374 import martin as s374
from regional374 import signals as s
from lineages367 import prepare as s367

REF = ROOT / "cellular_landscape/perstudy"
ATLAS = ROOT / "single_cell/markers/data"


def rows(blob):
    return list(csv.DictReader(io.StringIO(blob.decode()), delimiter="\t"))


def pairs51():
    s362.inventory()
    files, gsms, hashes = s362.primary()
    s362.match_units(files, gsms)
    pairs, _, _ = s362.strata(gsms)
    published = ileum362.summary()
    assert len(pairs) == 11 and hashes == published["geo_headers_sha256"]
    scopes = np.full(227413, -1, "i2")
    units = {u["unit"]: u for u in s.UNITS[51]}
    for j, pair in enumerate(pairs):
        for arm, region in enumerate(("inf", "adjacent")):
            item = pair[region]
            unit = units[item["unit"]]
            assert item["tissue"] == s362.TI and item["region"] == region
            assert item["condition"] == "CD" and item["n"] == int(unit["keep"])
            start = int(unit["local"])
            view = scopes[start : start + item["n"]]
            assert np.all(view == -1) and len(view) == item["n"]
            view[:] = 2 * j + arm
    assert tuple(np.bincount(scopes[scopes >= 0]).reshape(-1, 2).sum(0)) == (28896, 31953)
    return scopes, [f"P{i:02d}" for i in range(1, 12)]


def pairs44():
    info, d, selected, digest = s374.data()
    study = regional374.summary()
    records = rows(regional374.audit_tsv())
    pairs = study["pair_order"]
    scopes = np.full(len(selected), -1, "i2")
    assert len(selected) == 353899 and selected.sum() == 50962 and len(records) == 22
    assert pairs == [f"M{i:02d}" for i in range(1, 12) if i != 8]
    conflicts = {r["sample"] for r in records if r["status"] == "conflicting"}
    assert conflicts == {"GSM3972023", "GSM3972024"}
    assert set(info) == {r["sample"] for r in records}
    same = {}
    for row in records:
        gsm = row["sample"]
        region = row["region"]
        pid = row["pair"]
        assert same.setdefault(pid, info[gsm]["donor"]) == info[gsm]["donor"]
        assert region == info[gsm]["region"] and info[gsm]["chemistry"] == row["chemistry"]
        mask = selected & (d["sampleID"] == gsm)
        assert mask.sum() == int(row["profiles"]) == info[gsm]["n"]
        assert not np.any(scopes[mask] >= 0)
        if gsm in conflicts:
            assert pid == "M08"
            continue
        assert pid != "M08" and row["status"] == "aligned"
        side = (s374.CASE, s374.REF).index(region)
        scopes[mask] = 2 * pairs.index(pid) + side
    assert len(same) == len(set(same.values())) == 11
    assert not np.any((scopes >= 0) & ~selected)
    assert tuple(np.bincount(scopes[scopes >= 0]).reshape(-1, 2).sum(0)) == (25276, 19335)
    assert int((selected & (scopes < 0)).sum()) == 6351
    return scopes, pairs


def labels(i, scopes, keys):
    # Prove every local profile belongs to the reference atlas named cohort before
    # using local row offsets for sparse lookup.
    selected = np.load(s.S8 / "release/analysis_rows.npy", mmap_mode="r")
    assert len(selected) == 23031807
    source = [slice(int(u["a"]), int(u["b"])) for u in s.UNITS[i]]
    keep = np.concatenate([selected[sl] for sl in source])
    with np.load(ATLAS / str(i) / "cell.npz") as f:
        assert np.array_equal(f["row"], keep) and len(keep) == len(scopes)
        assert np.array_equal(f["cluster"], s.selected_ids(i, "cluster"))
    assert np.array_equal(s.selected_ids(i, "archive_row"), keep)
    known = s362.allowed_clusters()
    clusters = s.selected_ids(i, "cluster")
    codes = {v: keys.index(known[s.NAMES["cluster"][v]]["lineage"]) for v in np.unique(clusters)}
    lut = np.zeros(int(clusters.max()) + 1, "i2")
    for code, idx in codes.items():
        lut[code] = idx
    lineage = lut[clusters]
    raw = np.load(s.S9 / "population/lineage.npy", mmap_mode="r")
    assert np.array_equal(
        np.asarray(s.NAMES["lineage"])[np.concatenate([raw[sl] for sl in source])],
        np.asarray(keys)[lineage],
    )
    # Zero always means outside this arm selection. Internal codes map to
    # (paired donor, case or reference region, reference atlas lineage).
    return np.where(scopes < 0, 0, 1 + scopes * len(keys) + lineage).astype("<u2")


def verify367(bin51, pairs, keys, depth):
    shape = (len(pairs), 2, len(keys))
    n = np.bincount(bin51, minlength=1 + np.prod(shape))[1:].reshape(shape)
    original = rows(lineages367.donors_tsv())
    assert len(original) == len(pairs) * len(keys)
    for t in original:
        j = pairs.index(t["pair"])
        k = keys.index(t["lineage"])
        assert list(n[j, :, k]) == [int(t["profiles_1"]), int(t["profiles_2"])]
        assert (t["support"] == "eligible") == bool(
            ((n[j, :, k] >= 20) & (depth[j, :, k] >= 10000)).all()
        )
        assert list(n[j].sum(axis=1)) == [int(t["total_1"]), int(t["total_2"])]
    return n


def release_pages(buffer):
    if hasattr(buffer._mmap, "madvise"):
        buffer._mmap.madvise(mmap.MADV_DONTNEED)


def check_index(p, hashes, coverage, n):
    ptr = np.load(p / "ptr.npy", allow_pickle=False)
    assert ptr.shape == (len(hashes) + 1,) and ptr[0] == 0 and (np.diff(ptr) >= 0).all()
    assert not np.any((np.diff(ptr) > 0) & ~coverage)
    # Scan in bounded blocks. Sparse membership is equivalent to detection
    # only because every stored value is finite and strictly positive.
    loc = np.load(p / "row.npy", mmap_mode="r")
    val = np.load(p / "value.npy", mmap_mode="r")
    assert len(loc) == len(val) == ptr[-1] and loc.dtype == np.dtype("<i4")
    for offset in range(0, len(val), 262144):
        sl = slice(offset, offset + 262144)
        assert np.isfinite(val[sl]).all() and val[sl].min() > 0
        assert loc[sl].min() >= 0 and loc[sl].max() < n
        release_pages(loc)
        release_pages(val)
    offset = 0
    for k in np.flatnonzero(np.diff(ptr) > 0):
        block = loc[ptr[k] : ptr[k + 1]]
        assert len(block) < 2 or (block[1:] > block[:-1]).all(), (p.name, k)
        hashes[k].update(block)
        if ptr[k + 1] - offset > 262144:
            release_pages(loc)
            offset = ptr[k + 1]
    return sha256(ptr.tobytes()).hexdigest()


def release():
    s.audit_population()
    lineage = s367.canonical_lineages()
    keys = list(lineage)
    genes = (REF / "genes.txt").read_text().splitlines()
    assert genes == [r["gene"] for r in s362.rows(s.S8 / "core/genes.tsv")]
    assert len(genes) == len({x.upper() for x in genes}) == 25870
    cov = np.load(REF / "cover.npy", mmap_mode="r")
    units = s362.rows(REF / "units.tsv")
    manifest = dict(
        lineages=lineage,
        order=keys,
        genes_sha256=sha256((REF / "genes.txt").read_bytes()).hexdigest(),
        release="S388",
        n_genes=len(genes),
        index={},
    )
    data = {}
    for i, (select, nmeas) in [(51, (pairs51, 23229)), (44, (pairs44, 18089))]:
        scopes, pairs = select()
        code = labels(i, scopes, keys)
        depth = np.zeros(1 + len(pairs) * 2 * len(keys), "i8")
        active = []
        hashes = [sha256() for _ in genes]
        panel = None
        total = 0
        for j, u in enumerate(units):
            if int(u["id"]) != i or not int(u["keep"]):
                continue
            a, n = int(u["local"]), int(u["keep"])
            if not code[a : a + n].any():
                continue
            path = ATLAS / str(i) / str(j)
            covered = cov[j].astype(bool)
            mapping = np.load(s.S8 / "core/units" / u["unit"] / "genes.npy")
            assert np.array_equal(
                np.bincount(mapping[mapping >= 0], minlength=len(genes)) > 0, covered
            )
            if panel is None:
                panel = covered
            assert np.array_equal(panel, covered) and panel.sum() == nmeas
            index, counts = count_depth(s, u, code[a : a + n], mapping)
            np.add.at(depth, index, counts)
            ptr = check_index(path, hashes, panel, n)
            data[f"u{j}"] = code[a : a + n]
            active.append(dict(unit=j, n=n, ptr=ptr))
            total += int(np.count_nonzero(code[a : a + n]))
            # Release resident pages before moving to the next source unit.
        assert total == int((scopes >= 0).sum())
        assert len(active) == (22 if i == 51 else 2)
        matrix = depth[1:].reshape(len(pairs), 2, len(keys))
        if i == 51:
            verify367(code, pairs, keys, matrix)
        if i == 44:
            for r in rows(regional374.audit_tsv()):
                if r["status"] == "aligned":
                    j = pairs.index(r["pair"])
                    side = (s374.CASE, s374.REF).index(r["region"])
                    assert matrix[j, side].sum() == int(r["counts"])
        data["depth" + str(i)] = matrix
        data["coverage" + str(i)] = np.packbits(panel)
        data["rows" + str(i)] = np.frombuffer(
            b"".join(x.digest() for x in hashes), dtype="u1"
        ).reshape(-1, 32)
        manifest["index"][str(i)] = dict(units=active, pairs=pairs, n=total, measured=nmeas)
        print("study", i, "units", len(active), "selected", total, "panel", nmeas, flush=True)
    assert np.unpackbits(data["coverage51"] & data["coverage44"]).sum() == 17555
    buf = io.BytesIO()
    np.savez_compressed(buf, **data)
    return {"cohorts388.npz": buf.getvalue(), "index388.json": s362.encode(manifest)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable source checks.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    files = release()
    files["_digests.py"] = (
        "DIGEST=" + repr({k: sha256(v).hexdigest() for k, v in files.items()}) + "\n"
    ).encode()
    for name, blob in files.items():
        if args.write:
            (D / name).write_bytes(blob)
        else:
            assert (D / name).read_bytes() == blob, name
        print(name, len(blob), sha256(blob).hexdigest())
