"""Build or verify a static table from two named projects and two nested checks."""

import csv, gzip, hashlib, io, json, math, sys, tempfile
from pathlib import Path
from rules import MODELS, BASIC, FIELDS, HEADER, SOURCE_FIELDS, CUTOFF, STAT, ORDERS, classify, tags

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parent))
import regional374 as R
import ileum362 as S


def digest(b):
    return hashlib.sha256(b).hexdigest()


def rows(b):
    return csv.DictReader(io.StringIO(b.decode()), delimiter="\t")


def line(values):
    s = ["" if v is None else str(int(v)) if isinstance(v, bool) else str(v) for v in values]
    assert len(s) == len(HEADER) and all(
        "\t" not in x and "\n" not in x and "\r" not in x for x in s
    )
    return ("\t".join(s) + "\n").encode()


def tsv(info, records):
    a, b = records["atlas"], records["s362"]
    yield from (info[k] for k in BASIC)
    yield from (records[k][field] for k in MODELS for field in FIELDS)
    yield from (
        "log2 fold change",
        "95%",
        "two-sided moderated t",
        "BH within full original model",
        "TMM limma-voom with fixed donor effects",
        a["source"],
        b["source"],
        a["site"],
        b["site"],
        a["case"] + " minus " + a["ref"],
        b["case"] + " minus " + b["ref"],
        a["url"],
        b["url"],
        a["source_url"],
        b["source_url"],
    )
    yield from (records[k][field] for k in MODELS for field in ("key", "donors", "bh_tests"))
    yield "GSE134809 only. geo uses deposited counts of the same cells. v2 omits one v1 pair."


def original():
    assert R.SOURCE != S.SOURCE and len(R.MODELS) == 3
    inputs = {}
    labels = None
    for m in MODELS:
        x, y = (
            (S.tests_tsv(), S.missing_tsv()) if m == "s362" else (R.tests_tsv(m), R.missing_tsv(m))
        )
        inputs[m] = dict(tests=digest(x), missing=digest(y))
        symbols = [v["gene"] for data in (x, y) for v in rows(data)]
        assert len(symbols) == len(set(g.upper() for g in symbols)) == 25870
        if labels is None:
            labels = set(symbols)
        else:
            assert labels == set(symbols)
    return inputs, sorted(labels, key=str.upper)


def build(folder):
    hashes, symbols = original()
    meta = {}
    masks = {}
    offsets = []
    order = {k: [] for k in ORDERS}
    file = folder / "genes382.tsv"
    with file.open("wb") as f:
        f.write(line(HEADER))
        for i, symbol in enumerate(symbols):
            g = symbol.upper()
            data = R.compare(g)
            assert [data[k]["project"] for k in MODELS] == [
                "GSE134809",
                "GSE266616",
                "GSE134809",
                "GSE134809",
            ]
            assert [data[k]["donors"] for k in MODELS] == [10, 11, 10, 9]
            assert [data[k]["bh_tests"] for k in MODELS] == [11006, 15771, 10975, 11165]
            assert (
                data["s362"]["source"]
                != data["atlas"]["source"]
                == data["geo"]["source"]
                == data["v2"]["source"]
            )
            assert len({data[k]["key"] for k in MODELS}) == 4
            for k in MODELS:
                r = data[k]
                assert r["symbol"] == symbol and r["gene"] == g
                if k not in meta:
                    meta[k] = {x: r[x] for x in SOURCE_FIELDS}
                    meta[k].update(
                        role="primary" if k in ("atlas", "s362") else "sensitivity",
                        title="Terminal ileum" if k == "s362" else R.TITLES[k],
                    )
                assert all(meta[k][x] == r[x] for x in SOURCE_FIELDS)
                if r["status"] == "tested":
                    assert all(math.isfinite(r[x]) for x in STAT)
                    assert 0 <= r["p"] <= r["q"] <= 1 and r["lo"] <= r["effect"] <= r["hi"]
                else:
                    assert r["reason"] in ("filtered_by_expression", "outside_common_measurements")
                    assert all(r[x] is None for x in STAT)
            info = classify(data)
            for tag in tags(info, data):
                masks[tag] = masks.get(tag, 0) | (1 << i)
            # Missing statistics sort last. Whole-study q ties use that study's raw P.
            a, b = data["atlas"], data["s362"]

            def val(row, key):
                return row[key] if row["status"] == "tested" else 2.0

            for k, z in (("atlas", a), ("s362", b)):
                order[k].append((val(z, "q"), val(z, "p"), i))
            for key in ("p", "q"):
                order["max_" + key].append((max(val(a, key), val(b, key)), i))
            order["gene"].append((i,))
            order["effect"].append((-abs(a["effect"]) if a["status"] == "tested" else 1.0, i))
            offsets.append(f.tell())
            f.write(line(tsv(info, data)))
        offsets.append(f.tell())
    assert masks["primary_q"].bit_count() == 104 and masks["both"].bit_count() == 10744
    assert masks["same"].bit_count() == 7123 and masks.get("q", 0) == 0
    assert masks["p"].bit_count() == 457 and masks["both_p"].bit_count() == 482
    index = dict(
        version=1,
        cutoff=CUTOFF,
        models=meta,
        inputs=hashes,
        tsv=digest(file.read_bytes()),
        genes=[s.upper() for s in symbols],
        offsets=offsets,
        order={k: [t[-1] for t in sorted(order[k])] for k in ORDERS},
        masks={key: hex(n) for key, n in masks.items()},
    )
    raw = json.dumps(index, allow_nan=False, sort_keys=True, separators=(",", ":")).encode()
    packed = gzip.compress(raw, mtime=0, compresslevel=6)
    (folder / "index382.json.gz").write_bytes(packed)
    (folder / "_digest.py").write_text("SHA256=" + repr(digest(packed)) + "\n")
    print(len(symbols), "genes, TSV", file.stat().st_size, "index", len(packed), "bytes")
    print("Frozen inputs", hashes)
    print(
        {k: (v.bit_count(), (v & masks["primary_q"]).bit_count()) for k, v in sorted(masks.items())}
    )
    if folder != D:
        for name in ("index382.json.gz", "_digest.py", "genes382.tsv"):
            assert (folder / name).read_bytes() == (D / name).read_bytes()
        print("Recreated all result bytes from frozen inputs.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required.")
    assert sys.argv[1:] in ([], ["--write"])
    if sys.argv[1:]:
        build(D)
    else:
        with tempfile.TemporaryDirectory(dir=D) as tmp:
            build(Path(tmp))
