"""Build public annotations using the original local groups and the selected Step 8 rows."""

from pathlib import Path
import sys, csv, gzip, json, zipfile, io, collections

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
QC = ROOT / "HiMOHub_step60"
sys.path.insert(0, str(QC / "exports"))
import common
import numpy as np, h5py


def write(p, rows):
    with p.open("w") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def save(p, obj):
    p.write_text(json.dumps(obj, ensure_ascii=False, allow_nan=False, separators=(",", ":")))


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def subset(d, cols):
    return {k: d[k] for k in cols.split()}


def cluster(row):
    k = row["code"]
    assert row["previous"] == k + " · " + row["atlas"]
    out = subset(
        row,
        "id project code label n atlas atlas_n atlas_pct second second_n subtype subtype_n lineages subtypes top_markers source_label source_n source_linked fit_n extended_n median_genes median_mt_pct sample_n sample_linked donor_n donor_linked source_method",
    )
    out["label"] = row["previous"]
    return out


def release():
    allrows = []
    summaries = []
    classes = set()
    for i in range(260):
        doc = json.loads((QC / "by_study" / f"{i}.json").read_bytes())
        ref = common.info(i)
        d = doc["counts"] = subset(
            doc["counts"], "id project n clusters source_clusters source_profiles"
        )
        assert d["project"] == ref["project"] and d["n"] == ref["n"] == doc["n"]
        summaries.append(d)
        local = ref["fields"]["local"]
        pure = [cluster(r) for r in read(QC / "tables" / f"{i}.tsv")]
        lm = {}
        for j, (r, old, v) in enumerate(zip(doc["clusters"], local, pure, strict=True)):
            label = old["label"]
            assert v["label"] == r["previous"] == label and v["code"] == r["code"] == f"L{j + 1}"
            assert int(v["n"]) == old["n"] == r["n"]
            classes.add(r["atlas"])
            lm[r["label"]] = label
            doc["clusters"][j] = {
                **cluster(r),
                **subset(r, "labels support_stats has_rank has_cci"),
            }
        assert len(lm) == len(pure) == d["clusters"]
        doc["rows"] = [[lm[k], a, s, n] for k, a, s, n in doc["rows"]]
        per = collections.defaultdict(collections.Counter)
        for k, a, s, n in doc["rows"]:
            per[k][a] += n
        for v in pure:
            c = per[v["label"]]
            assert sum(c.values()) == int(v["n"]) and max(c.values()) == c[v["atlas"]] == int(
                v["atlas_n"]
            )
        with zipfile.ZipFile(ROOT / "HiMOHub_step42/visual42" / f"{i}.zip") as z:
            rows = csv.DictReader(io.StringIO(z.read("group_counts.tsv").decode()), delimiter="\t")
            assert [(r["label"], int(r["profiles"])) for r in rows if r["field"] == "local"] == [
                (v["label"], int(v["n"])) for v in pure
            ]
        save(HERE / "by_study" / f"{i}.json", doc)
        write(HERE / "tables" / f"{i}.tsv", pure)
        allrows.extend(pure)
    assert len(allrows) == 5210 and len(classes) == 33
    assert sum(int(r["n"]) for r in allrows) == 23031807
    allgroups = read(ROOT / "HiMOHub_step30/release/HiMOHub30_groups.tsv")
    assert [
        (r["id"], r["population"], r["profiles"]) for r in allgroups if r["level"] == "local"
    ] == [(v["id"], v["label"], v["n"]) for v in allrows]
    write(HERE / "annotations.tsv", allrows)
    write(HERE / "project_summary.tsv", summaries)
    print(
        "Verified original names and plot packages:",
        len(allrows),
        "clusters",
        len(classes),
        "cell classes",
    )


def key(i):
    codes = common.load(i)
    labels = common.previous(i)
    src = common.BASE / "h5ad" / f"{i}.h5ad"
    with h5py.File(src, "r") as h:
        assert h["obs/local/categories"].asstr()[:].tolist() == labels
        assert np.array_equal(h["obs/local/codes"][:], codes)
        cells = h["obs/_index"][:].tolist()
        assert len(cells) == len(codes)
        assert all(cell == f"HIM{i:03d}-C{j + 1:07d}".encode() for j, cell in enumerate(cells))
    file = HERE / "cells" / f"{i}.tsv.gz"
    tmp = file.with_suffix(".work")
    tails = [f"\tL{j + 1}\t{label}\n".encode() for j, label in enumerate(labels)]
    with (
        tmp.open("wb") as f,
        gzip.GzipFile(fileobj=f, filename="", mode="wb", compresslevel=2, mtime=0) as out,
    ):
        out.write(b"cell\tcode\tlocal\n")
        for start in range(0, len(codes), 8192):
            out.write(
                b"".join(
                    c + tails[k]
                    for c, k in zip(cells[start : start + 8192], codes[start : start + 8192])
                )
            )
    with gzip.open(tmp, "rb") as f:
        assert next(f) == b"cell\tcode\tlocal\n"
        for c, k in zip(cells, codes):
            assert next(f) == c + tails[k]
        assert not f.read(1)
    tmp.replace(file)


if __name__ == "__main__":
    assert __debug__
    for sub in ["by_study", "tables", "cells"]:
        (HERE / sub).mkdir(exist_ok=True)
    release()
    if "--tables" not in sys.argv:
        common.selected()
        common.run(key, range(260), 4)
