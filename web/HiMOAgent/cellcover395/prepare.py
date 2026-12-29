"""Freeze only the shared-denominator exceptions in mixed-panel studies."""

from pathlib import Path
from collections import Counter, defaultdict
import argparse, csv, hashlib, json, sys
import numpy as np

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
S8 = ROOT / "reference_atlas"
S9 = ROOT / "program_discovery/discovery/population"
S27 = ROOT / "cellular_landscape/perstudy"
S67 = ROOT / "single_cell/gene_index"
sys.path[:0] = [str(S8 / "release")]
from open_atlas import summary


def digest(b):
    return hashlib.sha256(b).hexdigest()


def encode(d):
    return (
        json.dumps(d, sort_keys=True, ensure_ascii=False, separators=(",", ":")) + "\n"
    ).encode()


def validate_cohort():
    db = summary()
    try:
        canonical = dict(db.execute("select lineage,n from analysis_lineages"))
        counts = dict(db.execute("select project,profiles from analysis_projects"))
        assert len(counts) == 260 and sum(counts.values()) == 23031807
        assert db.execute(
            "select count(*),sum(clusters),sum(n),sum(cell),sum(nucleus) from analysis_lineages"
        ).fetchone() == (33, 258, 23031807, 18770949, 4260858)
        allowed = dict(db.execute("select cluster,lineage from analysis_clusters"))
        assert len(allowed) == 258
        return canonical, counts, allowed
    finally:
        db.close()


def counts(rows, unit, names, idx, coverage, n):
    # Read just the 18 sparse slices for this named-cell unit.
    loc = S27 / "data" / str(unit["id"]) / str(rows)
    ptr = np.load(loc / "ptr.npy", allow_pickle=False)
    ix = np.load(loc / "row.npy", mmap_mode="r")
    values = np.load(loc / "value.npy", mmap_mode="r")
    assert len(ix) == len(values) == ptr[-1] and len(ptr) == 25871
    raw_mapping = np.load(S8 / "core/units" / unit["unit"] / "genes.npy")
    valid = raw_mapping[raw_mapping >= 0]
    present = np.bincount(valid, minlength=25870)[idx] > 0
    assert np.array_equal(present, coverage)
    result = np.zeros((len(idx), n), "i8")
    for k, g in enumerate(idx):
        start, stop = ptr[g : g + 2]
        if stop == start:
            continue
        assert present[k]
        chosen = ix[start:stop]
        data = values[start:stop]
        assert (data > 0).all() and np.isfinite(data).all()
        assert 0 <= chosen[0] <= chosen[-1] < len(names) and (chosen[1:] > chosen[:-1]).all()
        result[k] = np.bincount(names[chosen], minlength=n)
    return result


def generate():
    canonical, studies, allowed = validate_cohort()
    selected = np.load(S8 / "release/analysis_rows.npy", mmap_mode="r")
    raw = np.load(S9 / "lineage.npy", mmap_mode="r")
    cat = json.loads((S9 / "categories.json").read_text())
    clusters = np.load(S9 / "cluster.npy", mmap_mode="r")
    unit_no = np.load(S9 / "unit.npy", mmap_mode="r")
    assert len(selected) == len(raw) == len(clusters) == len(unit_no) == 23031807
    mapping = np.array(
        [cat["lineage"].index(allowed[t]) if t in allowed else -1 for t in cat["cluster"]]
    )
    registry = json.loads((D.parent / "unialias390/choices.json").read_text())
    genes = (S27 / "genes.txt").read_text().splitlines()
    assert len(genes) == len(set(genes)) == 25870
    symbols = sorted(registry["labels"])
    idx = np.array([genes.index(g) for g in symbols])
    options = {q: [symbols.index(g) for g in symbols_] for q, symbols_ in registry["terms"].items()}
    assert len(options) == 9 and len(idx) == 18
    cover = np.load(S27 / "cover.npy", mmap_mode="r")
    unit_table = defaultdict(list)
    with (S27 / "units.tsv").open() as inp:
        for j, u in enumerate(csv.DictReader(inp, delimiter="\t")):
            if int(u["keep"]):
                unit_table[int(u["id"])].append((j, u))
    assert sum(map(len, unit_table.values())) == cover.shape[0] == 2992
    labels = json.loads((S67 / "labels.json").read_text())
    lineage = defaultdict(list)
    packed = []
    for j, (i, level, text, n) in enumerate(labels):
        if level == "lineage":
            lineage[i].append(j)
            packed.append([j, i, text, n])
    assert len(packed) == 3429
    X = np.load(S67 / "data.npy", mmap_mode="r")
    exceptions = defaultdict(dict)
    observed = Counter()
    relation = {}
    partial = 0
    ranges = []
    for i in range(260):
        group = lineage[i]
        path = S27 / "data" / str(i)
        with np.load(path / "cell.npz", allow_pickle=False) as f:
            archive = f["row"]
            expected = f["lineage"]
        with np.load(path / "layout.npz", allow_pickle=False) as f:
            codes = f["lineage"].astype("i8")
        info = json.loads((path / "info.json").read_text())["fields"]["lineage"]
        assert (
            len(archive) == len(expected) == len(codes) == studies[unit_table[i][0][1]["project"]]
        )
        assert [[r["label"], r["n"]] for r in info] == [labels[j][2:] for j in group]
        n = len(group)
        assert 0 <= codes.min() and codes.max() < n
        cells = np.bincount(codes, minlength=n)
        assert cells.tolist() == [r["n"] for r in info]
        # Establish the correspondence from global reference atlas lineage code to
        # displayed lineage with every retained cell, not the category order.
        first = np.unique(codes, return_index=True)[1]
        assert np.array_equal(expected[first][codes], expected)
        for t, label, count in zip(expected[first], info, cells, strict=True):
            original = cat["lineage"][t]
            assert relation.setdefault(original, label["label"]) == label["label"]
            observed[original] += int(count)
        all_present = []
        parts = []
        seen = []
        offset = 0
        for j, u in unit_table[i]:
            size = int(u["keep"])
            a, b = int(u["a"]), int(u["b"])
            area = slice(offset, offset + size)
            assert offset == int(u["local"]) and b - a == size
            assert np.array_equal(archive[area], selected[a:b])
            assert np.array_equal(expected[area], raw[a:b])
            assert np.array_equal(raw[a:b], mapping[clusters[a:b]])
            unit_codes = np.unique(unit_no[a:b])
            assert len(unit_codes) == 1 and cat["unit"][unit_codes[0]] == u["unit"]
            ranges.append((a, b))
            active = cover[j, idx].astype(bool)
            all_present.append(active)
            parts.append(np.bincount(codes[area], minlength=n))
            seen.append(counts(j, u, codes[area], idx, active, n))
            offset += size
        assert offset == len(archive)
        occupancy = np.array(parts)
        detected = np.array(seen)
        panels = np.array(all_present)
        measured = panels.T @ occupancy
        positives = detected.sum(0)
        assert np.array_equal(occupancy.sum(0), cells)
        assert (positives <= measured).all() and (measured <= cells).all()
        assert np.array_equal(
            X[np.ix_(idx, group)][:, :, 1:], np.stack((measured, positives), axis=-1)
        )
        partial += int((panels != panels[:1]).any())
        for k, symbol in enumerate(symbols):
            state = "2" if positives[k].sum() else "1" if measured[k].sum() else "0"
            assert state == registry["states"][symbol][i]
        for term, keys in options.items():
            # Only these rows need a correction. When all candidates cover
            # all cells, or any covers none, marginals determine the intersection.
            eligible = panels[:, keys].all(1)
            common = occupancy[eligible].sum(0)
            counts_common = detected[eligible][:, keys].sum(0)
            sizes = measured[keys]
            for t, pos in enumerate(group):
                if sizes[:, t].min() == 0:
                    assert common[t] == 0 and not counts_common[:, t].any()
                elif sizes[:, t].min() == cells[t]:
                    assert common[t] == cells[t] and np.array_equal(
                        counts_common[:, t], positives[keys, t]
                    )
                else:
                    exceptions[term][str(pos)] = [int(common[t]), *counts_common[:, t].tolist()]
    ranges.sort()
    assert (
        ranges[0][0] == 0
        and ranges[-1][1] == 23031807
        and all(a[1] == b[0] for a, b in zip(ranges, ranges[1:]))
    )
    assert dict(observed) == canonical and len(relation) == len(set(relation.values())) == 33
    assert partial == 25 and sum(map(len, exceptions.values())) == 739
    print(
        "Verified",
        len(ranges),
        "units",
        len(packed),
        "project x lineage rows",
        len(packed) * len(idx),
        "marginal counts",
    )
    print("Mixed-panel projects", partial, "exceptions", {k: len(v) for k, v in exceptions.items()})
    hashes = {}
    # Freeze check values at the same granularity as a single API lookup.
    for label in sorted(relation.values()):
        cols = [r[0] for r in packed if r[2] == label]
        a = X[np.ix_(idx, cols)][:, :, 1:]
        hashes[label] = {term: digest(a[v].astype("<i8").tobytes()) for term, v in options.items()}
    return dict(
        release="S395",
        terms=registry["terms"],
        codes=relation,
        labels_hash=digest(encode(packed)),
        hashes=hashes,
        exceptions=exceptions,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    opts = p.parse_args()
    data = encode(generate())
    files = {"shared395.json": data, "_digest.py": ("SHA256=" + repr(digest(data)) + "\n").encode()}
    for name, b in files.items():
        if opts.write:
            (D / name).write_bytes(b)
        else:
            assert b == (D / name).read_bytes()
        print(name, len(b), digest(b))
