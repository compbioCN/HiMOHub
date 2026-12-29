from common import *
from concurrent.futures import ThreadPoolExecutor


def trait(z):
    if z["disease_id"] not in {"01.01", "02.01", "02.02", "06.01", "08.01", "01.02"}:
        return False
    s = z["trait"].lower()
    if any(
        k in s
        for k in (
            "medication",
            "covid",
            "eczema",
            "and related",
            "periapical",
            "apical periodont",
            "skin condition",
            "k04.5",
            "childhood",
            "antibody",
        )
    ):
        return False
    return any(
        k in s
        for k in (
            "rheumatoid arthrit",
            "crohn",
            "ulcerative colitis",
            "psoriasis",
            "periodontitis",
            "periodontal disease",
            "systemic lupus erythematosus",
        )
    )


manifest = {
    r["file_id"]: r
    for r in read(t / "manifest.tsv")
    if r["source"] == "GWAS Catalog" or r["modality"] == "基因注释"
}
studies = list(read(old / "genetics/trait.tsv"))


def build():
    chosen = [
        (r["project"], manifest[r["file_id"]])
        for r in studies
        if trait(r)
        and (
            int(manifest[r["file_id"]]["expected_bytes"]) < 220000000
            or r["project"] == "GCST90018897"
        )
    ]
    return [
        ("annotation", next(r for r in manifest.values() if r["modality"] == "基因注释"))
    ] + sorted(chosen, key=lambda x: int(x[1]["expected_bytes"]))


def copy(pair):
    k, r = pair
    p = work / k
    if not p.exists():
        with open(r["path"], "rb") as src, p.with_suffix(".tmp").open("wb") as dst:
            while z := src.read(1024**2):
                dst.write(z)
        assert p.with_suffix(".tmp").stat().st_size == int(r["expected_bytes"])
        p.with_suffix(".tmp").replace(p)
    with p.open("rb") as f:
        sha = hashlib.file_digest(f, "sha256").hexdigest()
    return [k, r["file_id"], r["name"], p.stat().st_size, sha, r["url"]]


if __name__ == "__main__":
    x = build()
    print(len(x), sum(int(r["expected_bytes"]) for k, r in x))
    with ThreadPoolExecutor(4) as pool:
        done = []
        for y in pool.map(copy, x):
            print(y[0], flush=True)
            done.append(y)
    write("gwas_source.tsv", "project file_id name bytes sha256 url", done)
