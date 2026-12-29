from base import *
import shutil, concurrent.futures

d = Path(os.environ["SC_CACHE"]) / "prot"
d.mkdir(exist_ok=True)
study = {
    x["project"]: x
    for x in rows(F / "multi/inventory.tsv")
    if not x["modality"].startswith(("空间", "病理"))
}
files = []
for r in rows(T / "manifest.tsv"):
    for k in r["projects"].split("|"):
        if k not in study:
            continue
        modality = study[k]["modality"]
        x = int(r["expected_bytes"])
        n = r["name"]
        take = (
            study[k]["status"] in ("review", "hold")
            and (x < 1.4e9 or n.endswith("sqlite"))
            and (not modality.startswith("单细胞") or x < 1e7 or "ADT" in n)
            and "MS King" not in k
        )
        if any(t in modality for t in ("代谢", "脂质")):
            take = True
        if x > 4.5e9:
            take = False
        files.append(
            dict(
                project=k,
                id=r["file_id"],
                name=n,
                size=x,
                study=study[k]["title"],
                modality=modality,
                disease=study[k]["disease_ids"],
                path=r["path"],
                include=int(take),
            )
        )
write("protein/files.tsv", files)


def copy(r):
    out = d / r["id"]
    if not out.is_file():
        shutil.copyfile(r["path"], out.with_suffix(".temp"))
        out.with_suffix(".temp").rename(out)
    assert out.stat().st_size == r["size"]
    return dict(
        file_id=r["id"],
        name=r["name"],
        sha256=hashlib.file_digest(out.open("rb"), "sha256").hexdigest(),
    )


if __name__ == "__main__":
    sel = sorted({r["id"]: r for r in files if r["include"]}.values(), key=lambda r: r["size"])
    print(len(sel), sum(r["size"] for r in sel), flush=True)
    with concurrent.futures.ThreadPoolExecutor(5) as pool:
        write("protein/inputs.tsv", pool.map(copy, sel))
