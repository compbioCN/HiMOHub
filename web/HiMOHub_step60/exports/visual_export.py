"""Refresh the local UMAP, full local legend, and counts table. Preserve all unrelated analyses."""

from common import *
import zipfile, fitz
from PIL import Image
from collections import Counter

src = ROOT / "HiMOHub_step30/visual30/legends.py"
# Include complete local legends in every project, even if groups fit on the map.
lib = src.read_text()
assert "('subtype','disease')" in lib
namespace = {}
exec(
    compile(
        lib.replace("('subtype','disease')", "('subtype','disease','local')"), str(src), "exec"
    ),
    namespace,
)
legend = namespace["legend"]
TITLES = dict(
    lineage="Cell type",
    subtype="Cell subtype",
    local="Leiden cluster",
    tissue="Tissue",
    modality="Assay",
    disease="Diagnosis",
    arm="Study group",
    treatment="Treatment",
    inflammation="Inflammation",
    sex="Sex",
    sample="Sample",
    donor="Donor",
    unit="Source unit",
    reference="Reference group",
)


def publish(row):
    idx, project, n, k, placed, key = row
    i = int(idx)
    old, new = previous(i), labels(i)
    m = json.loads((HERE / "maps/labels.json").read_bytes())[str(i)]
    assert m["old"] == old and m["labels"] == new and key == "local"
    mapping = dict(zip(old, new))
    png = (HERE / f"maps/{i}_local.png").read_bytes()
    with Image.open(io.BytesIO(png)) as image:
        assert image.size == (2540, 1590) and abs(image.info["dpi"][0] - 240) < 0.1
        image.verify()
    source = ROOT / f"HiMOHub_step42/visual42/{i}.zip"
    target = HERE / f"visual30/{i}.zip"
    assert not (HERE / "release.json").exists()
    tmp = target.with_suffix(".tmp")
    with zipfile.ZipFile(source) as z:
        manifest = json.loads(z.read("manifest.json"))
        assert (
            manifest["id"] == i
            and manifest["project"] == project
            and int(n) == manifest["profiles"]
            and int(k) == len(old) == manifest["dimensions"]["local"]
        )
        manifest["placed_labels"]["local"] = int(placed)
        manifest["local_annotation"] = (
            "Local cluster labels incorporate marker and atlas evidence. Per-cell lineage and subtype are unchanged. Complete names are in legends.pdf and group_counts.tsv."
        )
        counts = csv.DictReader(io.StringIO(z.read("group_counts.tsv").decode()), delimiter="\t")
        buf = io.StringIO()
        w = csv.DictWriter(buf, counts.fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        actual = {}
        for v in counts:
            if v["field"] == "local":
                actual[v["label"]] = int(v["profiles"])
                v["label"] = mapping[v["label"]]
            w.writerow(v)
        assert actual == {x["label"]: x["n"] for x in info(i)["fields"]["local"]}
        pdf = legend(buf.getvalue(), manifest, TITLES)
        with fitz.open(stream=pdf, filetype="pdf") as f:
            text = (
                "\n".join(p.get_text() for p in f)
                .replace("\xa0", " ")
                .replace("ꞏ", "·")
                .replace("\xad", "-")
            )
            assert all(x in text for x in new), (i, [x for x in new if x not in text])
        updates = {
            "UMAP_local.png": png,
            "legends.pdf": pdf,
            "group_counts.tsv": buf.getvalue().encode(),
            "manifest.json": json.dumps(manifest, ensure_ascii=False, indent=2).encode(),
        }
        with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_STORED) as out:
            for key in z.namelist():
                out.writestr(key, updates[key] if key in updates else z.read(key))
        with zipfile.ZipFile(tmp) as verify:
            assert verify.testzip() is None
            for key in z.namelist():
                if key in updates:
                    assert verify.read(key) == updates[key]
                else:
                    assert verify.getinfo(key).CRC == z.getinfo(key).CRC
    tmp.replace(target)
    atomic(
        HERE / f"audit/map{i}.json",
        dict(
            id=i,
            clusters=len(old),
            placed=int(placed),
            digest=digest(i),
            bytes=target.stat().st_size,
        ),
    )


if __name__ == "__main__":
    rows = [s.split("\t") for s in (HERE / "logs/maps.tsv").read_text().splitlines()]
    assert len(rows) == 260 and {int(r[0]) for r in rows} == set(range(260))
    run(publish, rows, 8)
