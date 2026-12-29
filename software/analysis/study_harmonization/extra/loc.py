import sqlite3, csv, os, collections, sys, pathlib, re
from pathlib import Path

here = Path(__file__).resolve().parent
A = Path(os.getenv("HIMOHUB_SOURCE_REGISTRY", here.parent.parent / "source_registry"))
P = Path(os.getenv("HIMOHUB_STUDY_ATLAS", here.parent.parent / "study_atlas"))
C = sqlite3.connect(
    (A / "source_registry.sqlite").resolve().as_uri() + "?mode=ro&immutable=1",
    uri=True,
    check_same_thread=False,
)
C.row_factory = sqlite3.Row


def inv(name):
    with open(P / ("inventory/" + name + ".tsv")) as f:
        yield from csv.DictReader(f, delimiter="\t")


def save(name, data):
    with open(here / (name + ".tsv"), "w") as f:
        w = csv.DictWriter(f, list(data[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)


F = {
    r["file_id"]: r
    for r in inv("files")
    if any(
        t.split("/")[0] in ["HCA", "OMIX", "ArrayExpress", "DDBJ GEA"]
        for t in r["projects"].split("|")
    )
}
Pr = {
    r["project"]: r
    for r in inv("projects")
    if r["source"] in ["HCA", "OMIX", "ArrayExpress", "DDBJ GEA"]
    and r["accession"] not in ["E-MTAB-16999", "E-MTAB-16986"]
}
Y = collections.defaultdict(list)
for r in F.values():
    for g in r["projects"].split("|"):
        Y[g].append(r)


def geos(g):
    return C.execute("select * from geo_samples where project=? order by sample_id", (g,))


def listg(g, limit=4):
    print(g, Pr[g]["title"])
    for i, r in enumerate(geos(g)):
        if i >= limit:
            break
        print(r["sample_id"], r["title"], r["characteristics_json"][:300])
    print(*sorted(x["name"] for x in Y[g] if x["category"] != "annotation")[:4])


_paths = {
    r[0]: r[1] for r in C.execute("select file_id,original_path from file_index") if r[0] in F
}


def path(tag):
    return Path(_paths[tag])


if __name__ == "__main__":
    for g in sys.argv[1:]:
        listg("GEO/GSE" + g)
cache = Path(os.getenv("GEOCACHE", "work"))


def single(tag):
    (r,) = [r for k, r in F.items() if k.startswith(tag)]
    return r


def cp(tag):
    import hashlib

    r = single(tag)
    x = r["file_id"]
    target = cache / r["name"]
    cache.mkdir(exist_ok=True)
    if target.exists():
        assert (
            target.stat().st_size == int(r["expected_bytes"]) and (cache / (x + ".sha")).is_file()
        )
        return target
    temp = cache / (x + ".tmp")
    h = hashlib.sha256()
    with open(path(x), "rb") as src, temp.open("xb") as dst:
        while b := src.read(8 * 1024 * 1024):
            dst.write(b)
            h.update(b)
    assert temp.stat().st_size == int(r["expected_bytes"])
    (cache / (x + ".sha")).write_text(h.hexdigest())
    temp.replace(target)
    return target


def checked_open(p, mode):
    import gzip

    with open(p, "rb") as f:
        compressed = f.read(2) == b"\x1f\x8b"
    return (gzip.open if compressed else open)(p, mode)
