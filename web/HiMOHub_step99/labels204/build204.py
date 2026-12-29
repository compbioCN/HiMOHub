"""Build only reconciled study plot archives. Frozen data and analyses are read-only."""

from collections import Counter
from pathlib import Path
import csv, io, json, re, hashlib, zipfile, copy

D = Path(__file__).resolve().parent
W = D.parents[1]
SRC = W / "HiMOHub_step67/visual42"
CLIN = W / "HiMOHub_step46/clinical"
FILES = D / "visual42"
REGISTRY = json.loads((CLIN / "index/registry.json").read_bytes())
FIELDS = "stratified_counts.tsv"
EXTRA = "README.txt"


def rows(raw):
    return csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t")


def checksum(raw):
    return hashlib.sha256(raw).hexdigest()


def donor_summary(raw):
    grouped = {}
    for r in rows(raw):
        if r["field"] == "donor":
            grouped[r["label"]] = int(r["group_total"])
    return grouped


def check_table(i, raw, names):
    """Verify only public aliases, never export individual identifiers to the audit."""
    reg = REGISTRY[i]
    counts = {}
    for r in rows(raw):
        k = r["field"]
        x = reg["fields"][k]
        if k in ("sample", "donor"):
            expect = f"HIM{i:03d}-" + ("D" if k == "donor" else "S") + r"[0-9]{5}"
            if not re.fullmatch(expect, r["label"]):
                raise ValueError("Expected public coding.")
        if k == "unit" and not re.fullmatch(r"U[0-9]{4}", r["label"]):
            raise ValueError("Expected public unit.")
        if r["title"] != x["title"] or r["role"] != x["role"] or int(r["omitted"]) != x["omitted"]:
            raise ValueError(f"Field metadata drift in project {i}.")
        j = x["labels"].index(r["label"])
        if int(r["group_total"]) != x["totals"][j] or r["cell_type"] not in names:
            raise ValueError(f"Group metadata drift in project {i}.")
        key = k, j, r["cell_type"]
        if key in counts:
            raise ValueError(f"Duplicate grouped entry in project {i}.")
        counts[key] = int(r["count"])
    for k, x in reg["fields"].items():
        for j, total in enumerate(x["totals"]):
            if sum(counts[k, j, n] for n in names) != total:
                raise ValueError(f"Group total drift in project {i}.")
    return counts


def reconcile(i, path):
    original = (SRC / f"{i}.zip").read_bytes()
    current = path.read_bytes()
    reg = REGISTRY[i]
    with zipfile.ZipFile(io.BytesIO(original)) as src:
        if len(set(src.namelist())) != len(src.namelist()) or src.testzip() is not None:
            raise ValueError(f"Invalid original archive {i}.")
        prev = src.read(FIELDS)
        if current == prev:
            return None
        names = [r["label"] for r in rows(src.read("group_counts.tsv")) if r["field"] == "lineage"]
        check_table(i, current, names)
        m = json.loads(src.read("manifest.json"))
        legacy = m["comparison"]["key"]
        default = reg["default"]
        if m["id"] != i or m["profiles"] != sum(reg["fields"]["all"]["totals"]):
            raise ValueError("Study mismatch.")
        added = [k for k in reg["fields"] if k not in m["clinical_fields"]]
        old, new = donor_summary(prev), donor_summary(current)
        if not old.items() <= new.items():
            raise ValueError(f"Existing public aliases changed in project {i}.")
        actual = {
            k: dict(
                title=d["title"],
                groups=len(d["labels"]),
                linked=sum(d["totals"]),
                omitted=d["omitted"],
            )
            for k, d in reg["fields"].items()
        }
        # Keep the static chart and its source table tied to their original field.
        chart = actual[legacy]
        for r in rows(src.read("composition_bar.tsv")):
            if (
                r["field"] != m["comparison"]["group"]
                or r["group"] not in reg["fields"][legacy]["labels"]
            ):
                raise ValueError(f"Unknown static comparison in project {i}.")
        url = f"/study?id={i}&tab=composition&metric=pooled&group=lineage&by={default}"
        paragraphs = [
            m["project"] + "  |  " + format(m["profiles"], ",") + " named profiles",
            f"The saved comparison uses {chart['title']} ({legacy}). "
            "Its profiles and percentages are in composition_bar.tsv. The original figures and their source counts are unchanged.",
            f"The current profile comparison uses {actual[default]['title']} ({default}) by default. "
            f"Open {url} on HiMOHub.",
            f"Use {FIELDS} for current atlas cell type counts across all available groupings. "
            f"This is the same table as /v42/groups/{i}.tsv. "
            "Choose one field at a time. Within each group the denominator is repeated for every cell type. "
            "Profiles without a label are omitted from that field.",
            "Use group_counts.tsv for the categories drawn in the saved maps. "
            "Project cell types pool project clusters by dominant type. Atlas types and subtypes are assigned per profile.",
        ]
        if old != new:
            paragraphs.append(
                f"The archived plot data linked {sum(old.values()):,} profiles to {len(old)} study donor codes. "
                f"The current field links {sum(new.values()):,} profiles to {len(new)} study donor codes. "
                "Codes are local to this study. Use the group sizes in each donor model for that comparison."
            )
        m["clinical_fields"] = list(reg["fields"])
        m["source_metadata"] = (
            "The saved images retain their original grouping. Use stratified_counts.tsv for current group assignments and README.txt for the comparison fields."
        )
        m["group_counts204"] = dict(
            table=FIELDS,
            download=f"/v42/groups/{i}.tsv",
            field=default,
            link=url,
            chart_field=legacy,
            chart_table="composition_bar.tsv",
            groups=actual,
            archive_donor_codes=len(old),
            archive_donor_linked=sum(old.values()),
        )
        changes = {
            FIELDS: current,
            "manifest.json": (json.dumps(m, ensure_ascii=False, indent=2) + "\n").encode(),
            EXTRA: ("\n\n".join(paragraphs) + "\n").encode(),
        }
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w") as out:
            for item in src.infolist():
                raw = changes.get(item.filename)
                out.writestr(copy.copy(item), src.read(item) if raw is None else raw)
            info = zipfile.ZipInfo(EXTRA, src.getinfo("manifest.json").date_time)
            out.writestr(info, changes[EXTRA])
        content = buf.getvalue()
        with zipfile.ZipFile(io.BytesIO(content)) as out:
            if out.testzip() is not None:
                raise ValueError("Revised archive CRC failed.")
            assert set(out.namelist()) == set(src.namelist()) | {EXTRA}
            assert all(out.read(k) == src.read(k) for k in src.namelist() if k not in changes)
            assert out.read(FIELDS) == current
        dest = FILES / f"{i}.zip"
        if dest.exists():
            if dest.read_bytes() != content:
                raise ValueError(f"Existing candidate changed for {i}.")
        else:
            with dest.open("xb") as f:
                f.write(content)
        return dict(
            id=i,
            project=m["project"],
            bytes=len(content),
            sha256=checksum(content),
            source_sha256=checksum(original),
            groups_sha256=checksum(current),
            added=added,
            chart=legacy,
            default=default,
            old_codes=len(old),
            old_linked=sum(old.values()),
            current_codes=len(new),
            current_linked=sum(new.values()),
        )


def build():
    FILES.mkdir(exist_ok=True)
    plans = []
    for path in sorted((CLIN / "groups").glob("*.tsv"), key=lambda x: int(x.stem)):
        result = reconcile(int(path.stem), path)
        if result:
            plans.append(result)
    assert len(plans) == 25
    assert set(f.name for f in FILES.iterdir()) == {str(p["id"]) + ".zip" for p in plans}
    record = (json.dumps(plans, indent=1) + "\n").encode()
    target = D / "changes204.json"
    if target.exists():
        assert target.read_bytes() == record
    else:
        with target.open("xb") as f:
            f.write(record)
    print("Revised archives", len(plans), "bytes", sum(p["bytes"] for p in plans))
    print("New fields", Counter(k for p in plans for k in p["added"]))
    print("Donor mappings", sum(p["old_codes"] != p["current_codes"] for p in plans))
    print(
        "Displayed comparison differs from current profile default",
        sum(p["chart"] != p["default"] for p in plans),
    )
    print("PASS")


if __name__ == "__main__":
    build()
