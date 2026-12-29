"""Keep probe-level units for non-messenger RNA; retrieve their named targets."""

from prepare import *
import functools


@functools.lru_cache(None)
def load(g):
    table = {}
    for r in ref.open_gz(g):
        if g == "GPL21572":
            label = r["Transcript ID(Array Design)"]
        elif g == "GPL22462":
            label = " / ".join(
                dict.fromkeys(
                    s for s in [r["family"], r["functional_region"]] if s and s not in ("NA", "---")
                )
            )
        elif g == "GPL19978":
            label = r["circRNA"]
        elif g == "GPL19162":
            label = r["miRNA"]
        else:
            label = r["miRNA_ID"]
        if label and label not in ("NA", "---"):
            table[r["ID"]] = label
    return table


records = rows(P / "maps/matrix_audit.tsv")
master = {}
a = read(P / "arrays.json")
for r in records:
    if int(r["genes"]):
        continue
    k, g = r["key"], r["platform"]
    ids = [s.split("\t")[0] for s in (S / (k + ".txt")).read_text().splitlines()]
    labels = [load(g).get(id, "") for id in ids]
    count = Counter(t.upper() for t in labels)
    upper = {i.upper() for i in ids}
    valid = [
        t
        for t, id in zip(labels, ids)
        if t and count[t.upper()] == 1 and (t.upper() not in upper or t.upper() == id.upper())
    ]
    if g == "GPL22462":
        kind = "HERV"
        note = "Each row is a separate retroviral probe. Search by probe ID or filter Features by region."
    elif g == "GPL19978":
        kind = "circRNA"
        note = "Circular RNA signals are reported separately from host genes."
    else:
        kind = "miRNA" if g != "GPL21572" else "small RNA"
        note = "Probe signals are shown by target RNA, without merging them into precursor genes."
    valid = [t for t in valid if t.lower().startswith("hsa")] + valid
    if g == "GPL22462":
        valid = []
    examples = list(dict.fromkeys(valid + ids))[:7]
    with gzip.open(P / "data" / (k + ".targets.gz"), "wt") as f:
        for id, lab in zip(ids, labels):
            f.write(id + "\t" + lab + "\n")
    master[k] = dict(
        target_kind=kind, targets_named=len(ids) - count[""], array_note=note, example=examples
    )
    r.update(
        status="target-level",
        basis=g + " source probe and target labels. No gene aggregation.",
        limitations=note,
        low_coverage_reason="RNA target level",
    )
    print(k, master[k])
dump(P / "maps/matrix_audit.tsv", records)
builder.save(P / "native.json", master)
