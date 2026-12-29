"""Rebuild the planned file and exact many-to-many link inventory without touching downloads."""

from pathlib import Path
import zipfile, tarfile, csv, gzip, json, re, hashlib, os, collections, io, datetime

root = Path(__file__).resolve().parents[1]
src = Path(os.getenv("HIMOHUB_SOURCE", root.parent))
out = root / "tables"
for d in ["tables", "logs", "report"]:
    (root / d).mkdir(exist_ok=True)
base = Path(os.getenv("HIMOHUB_DOWNSTREAM", src / "HiMOHub_downstream")).expanduser().resolve()


def safe(s):
    s = re.sub(r"[/\\\x00-\x1f\x7f]", "_", s).strip(" .") or "_"
    return (
        s
        if len(s.encode()) <= 230
        else s.encode()[:190].decode(errors="ignore")
        + "_"
        + hashlib.sha256(s.encode()).hexdigest()[:12]
    )


def key(url, rng):
    return hashlib.sha256((url + "\n" + rng).encode()).hexdigest()


def table(f, header):
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(header.split())
    return w


with tarfile.open(src / "HiMOHub_bamboo_root_v3.tar.gz") as tf:
    rows = [
        r
        for r in map(json.loads, gzip.open(tf.extractfile("hi_download/manifest.jsonl.gz")))
        if not r["image"]
    ]
with zipfile.ZipFile(src / "HiMOHub_resume_v4.pyz") as z:
    v4 = {r["key"]: r for r in json.loads(z.read("targets.json"))}
with zipfile.ZipFile(next(src.glob("*仅下游*.zip"))) as z:
    with gzip.open(z.open("01_定量结果与注释.tsv.gz"), "rt", encoding="utf-8-sig") as f:
        meta = {key(r["下载地址"], r["HTTP_Range"]): r for r in csv.DictReader(f, delimiter="\t")}
    with (out / "diseases.tsv").open("w") as f:
        w = table(f, "disease_id system disease")
        for d in csv.DictReader(
            io.StringIO(z.read("60病种.tsv").decode("utf-8-sig")), delimiter="\t"
        ):
            w.writerow([d["病种编号"], d["系统"], d["病种"]])
assert len(meta) == len(rows)
projects = set()
with (out / "manifest.tsv").open("w") as f, (out / "links.tsv").open("w") as g:
    files = table(
        f,
        "file_id name path expected_bytes projects modality category role source url byte_range md5 sha256 reason",
    )
    links = table(g, "file_id project disease_id disease system modality link_path")
    for r in rows:
        k = key(r["url"], r["rng"])
        m = meta[k]
        actual = v4.get(k, r)
        name = safe(r["name"])
        path = base / "objects" / k[:2] / k / name
        assert actual["size"] and len({p[3] for p in r["paths"]}) == 1
        ps = sorted({p[2] for p in r["paths"]})
        files.writerow(
            [
                k,
                name,
                path,
                actual["size"],
                "|".join(ps),
                r["paths"][0][3],
                "result" if m["下载范围"] == "结果文件" else "annotation",
                m["文件角色"],
                m["来源"],
                r["url"],
                r["rng"],
                actual["md5"],
                actual["sha256"],
                m["判定依据"],
            ]
        )
        for part in r["paths"]:
            s, d, p, t = part
            dcode, _, dname = d.partition("_")
            link = base / "systems" / Path(*(safe(q) for q in part)) / "data" / name
            if s != "共用":
                projects.add(p)
            links.writerow([k, p, dcode if dname else "", dname or d, s, t, link])
print(len(rows), "files", len(projects), "projects")
