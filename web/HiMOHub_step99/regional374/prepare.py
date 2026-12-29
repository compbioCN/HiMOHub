"""Apply the paired S362 design to source-aligned Martin 2019 resection pairs."""

import csv, io, os, gzip, json, sys, hashlib, subprocess, tempfile
from pathlib import Path

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parent))
import ileum362
from ileum362.prepare import rows, table, encode, S8

DIGEST = {
    "library_audit374.tsv": "82e995c40d3690536cf37350ef9797dbbec0e8fa58d6d3fc38e7f40e2f1a6695",
    "counts_atlas374.tsv.gz": "55ed00278ed135bf6fb217c9ce2c5a433022710e98a53892c1cfe28fe2a0abe2",
    "counts_geo374.tsv.gz": "1459cee962652aa0a2c6e7d1de4acfc6af3b8a66e50e110f3413249a33787357",
}
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"


def pack(x):
    return gzip.compress(x, compresslevel=6, mtime=0)


def parse(b):
    return list(csv.DictReader(io.StringIO(b.decode()), delimiter="\t"))


def sha(b):
    return hashlib.sha256(b).hexdigest()


def fit(model, genes, inputs, all_records):
    samples = [
        dict(r)
        for r in all_records
        if r["status"] == "aligned" and (model != "v2" or r["chemistry"] == "v2")
    ]
    cols = [r["sample"] for r in samples]
    assert len(cols) == (18 if model == "v2" else 20)
    matrix = [{k: r[k] for k in ["gene", *cols]} for r in inputs]
    counts = table(matrix)
    measured = {r["gene"] for r in matrix}
    assert len(measured) == len(matrix) == (18062 if model == "geo" else 18089)
    assert measured <= set(genes)
    for r in samples:
        r["group"] = int(r["region"] == "Ileal Involved")
        r["depth"] = sum(int(z[r["sample"]]) for z in matrix)
        if model != "geo":
            assert r["depth"] == int(r["counts"])
    with tempfile.TemporaryDirectory(prefix="study_", dir=D) as tmp:
        folder = Path(tmp)
        (folder / "counts.tsv").write_bytes(counts)
        (folder / "qc.tsv").write_bytes(table(samples))
        env = dict(os.environ, TMPDIR=tmp, R_USER=tmp)
        subprocess.run(
            ["Rscript", "--vanilla", str(D / "paired.R"), model], check=True, cwd=folder, env=env
        )
        meta = rows(folder / "fit.tsv")[0]
        tests = rows(folder / "tested.tsv")
        pairs = (folder / "pairs.bin").read_bytes()
        filtered = set((folder / "filtered.txt").read_text().splitlines())
    tested = {r["gene"] for r in tests}
    assert len(tested) == int(meta["tested"]) == len(tests)
    assert not tested & filtered and tested | filtered == measured
    excluded = [
        dict(
            gene=g,
            reason="filtered_by_expression" if g in filtered else "outside_common_measurements",
        )
        for g in genes
        if g not in tested
    ]
    info = {
        k: v if k in ("r", "limma", "edgeR") else int(v) if v.isnumeric() else float(v)
        for k, v in meta.items()
    }
    info.update(
        model=tests[0]["model"],
        variant=model,
        measured=len(measured),
        outside_common_measurements=len(genes) - len(measured),
        profiles_1=int(tests[0]["profiles_involved"]),
        profiles_2=int(tests[0]["profiles_uninvolved"]),
        profiles=sum(int(r["profiles"]) for r in samples),
        paired_donors=len(cols) // 2,
        pair_order=[r["pair"] for r in samples if r["group"] == 1],
        min_counts=min(r["depth"] for r in samples),
        min_profiles=min(int(r["profiles"]) for r in samples),
        chemistry_v1=sum(r["chemistry"] == "v1" for r in samples) // 2,
        chemistry_v2=sum(r["chemistry"] == "v2" for r in samples) // 2,
        input_sha256=sha(counts),
        status="exploratory",
    )
    print(model, info, flush=True)
    print(
        [
            (
                r["gene"],
                round(float(r["effect"]), 4),
                round(float(r["p"]), 6),
                round(float(r["q"]), 6),
                int(r["pairs_higher"]),
            )
            for r in tests
            if r["gene"] in ("S100A8", "S100A9", "IL1B")
        ],
        flush=True,
    )
    out = {
        f"tests_{model}374.tsv.gz": pack(table(tests)),
        f"missing_{model}374.tsv.gz": pack(table(excluded)),
        f"pairs_{model}374.bin": pairs,
    }
    if model == "v2":
        out["counts_v2374.tsv.gz"] = pack(counts)
    else:
        assert sha(pack(counts)) == DIGEST[f"counts_{model}374.tsv.gz"]
    return info, out


def release():
    for k, h in DIGEST.items():
        assert sha((D / k).read_bytes()) == h
    samples = rows(D / "library_audit374.tsv")
    assert len(samples) == 22 and sum(int(r["profiles"]) for r in samples) == 50962
    assert [r["sample"] for r in samples if r["status"] != "aligned"] == [
        "GSM3972023",
        "GSM3972024",
    ]
    atlas = [r["gene"] for r in rows(S8 / "core/genes.tsv")]
    assert len(atlas) == len(set(x.upper() for x in atlas)) == 25870
    assert set(atlas) == {
        r["gene"] for r in parse(ileum362.tests_tsv()) + parse(ileum362.missing_tsv())
    }
    result = {}
    data = {}
    for k in ("atlas", "geo", "v2"):
        raw = parse(
            gzip.decompress(
                (D / f"counts_{'geo' if k == 'geo' else 'atlas'}374.tsv.gz").read_bytes()
            )
        )
        info, files = fit(k, atlas, raw, samples)
        assert info["paired_donors"] == len(info["pair_order"])
        data[k] = info
        result.update(files)
    result["models374.json"] = encode(data)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    assert sys.argv[1:] in ([], ["--write"])
    files = release()
    digests = dict(DIGEST)
    for k, b in files.items():
        if sys.argv[1:] == ["--write"]:
            (D / k).write_bytes(b)
        assert (D / k).read_bytes() == b
        digests[k] = sha(b)
    payload = "DIGEST=" + json.dumps(digests, indent=4, sort_keys=True) + "\n"
    if sys.argv[1:] == ["--write"]:
        (D / "_digests.py").write_text(payload)
    assert (D / "_digests.py").read_text() == payload
    print("Verified", len(digests), "source and result files.")
