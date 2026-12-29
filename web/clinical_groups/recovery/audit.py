from pathlib import Path
from collections import Counter, defaultdict
import csv, json, gzip, numpy as np, re

p = Path(__file__).resolve().parents[2]


def table(f):
    return csv.DictReader(
        (gzip.open if str(f).endswith(".gz") else open)(p / f, "rt"), delimiter="\t"
    )


def save(f, data):
    if not data:
        return
    with open(f, "w") as o:
        w = csv.DictWriter(o, list(data[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)


units = [u for u in table("cellular_landscape/perstudy/units.tsv") if int(u["keep"])]
allunits = defaultdict(list)
for u in units:
    allunits[int(u["id"])].append(u)
mi = {v["unit"]: v for v in table("reference_atlas/core/atlas.tsv")}


def meta(u):
    return json.loads((p / "reference_atlas" / mi[u["unit"]]["path"] / "meta.json").read_text())


def info(i):
    return json.loads((p / f"cellular_landscape/perstudy/data/{i}/info.json").read_text())


def fullfield(i, x):
    return "|".join(y["label"] for y in info(i)["fields"][x])


def get_geo():
    projects = {u["project"] for u in units if u["project"].startswith("GEO/")}
    out = {}
    for v in table("source_registry/tables/geo_samples.tsv.gz"):
        if v["project"] not in projects:
            continue
        k = v["project"], v["sample_id"]
        if k in out and out[k]["characteristics_json"] != v["characteristics_json"]:
            raise ValueError(k)
        out[k] = v
    return out


def link(u, geo):
    m = meta(u)
    a = " ".join(str(m.get(k, "") or "") for k in ("source_name", "name", "member"))
    sx = set(re.findall("GSM[0-9]+", a.upper()))
    if len(sx) != 1:
        return None
    return geo.get((u["project"], sx.pop()))


if __name__ == "__main__":
    g = get_geo()
    print(len(g))
    data = []
    samples = []
    tab = []
    for i, u in sorted(allunits.items()):
        d = info(i)
        l = d["fields"]
        us = [k for k in u if k["source"] != "incoming"]
        ls = [(k, link(k, g)) for k in us]
        hits = [t for _, t in ls if t]
        d = dict(
            id=i,
            project=d["project"],
            donors=d["donors"],
            units=len(u),
            geo=len(hits),
            arm=fullfield(i, "arm"),
            disease=fullfield(i, "disease"),
            tissue=fullfield(i, "tissue"),
        )
        for k, v in ls:
            if not v:
                continue
            samples.append(
                dict(
                    id=i,
                    index=k["local"],
                    kept=k["keep"],
                    gsm=v["sample_id"],
                    label=v["title"],
                    chr=v["characteristics_json"],
                )
            )
        attrs = defaultdict(set)
        for v in hits:
            for z in json.loads(v["characteristics_json"] or "[]"):
                n, _, s = z.partition(":")
                if s.strip():
                    attrs[n.strip().lower()].add(s.strip())
        for q, c in attrs.items():
            if (
                len(c) <= 1
                or len(c) > 15
                or any(
                    a in q.lower()
                    for a in (
                        "patient",
                        "donor",
                        "subject id",
                        "barcode",
                        "sequence",
                        "age",
                        "race",
                        "ethnic",
                        "gender",
                        "sex",
                        "index",
                    )
                )
            ):
                continue
            tab.append(dict(id=i, project=d["project"], key=q, labels="|".join(sorted(c))))
        data.append(d)
    save("projects.tsv", data)
    save("geo-fields.tsv", tab)
