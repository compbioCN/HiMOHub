"""Marker-only candidates for project clusters. No votes or labels are inputs."""

from pathlib import Path
import collections, math, csv, json

H = Path(__file__).resolve().parent
ROOT = H.parents[1]


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, rows):
    with (H / name).open("w") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


LINE = {
    r["id"]: r["label"]
    for r in read(ROOT / "program_catalog/core/data/map_key.tsv")
    if r["map"] == "all"
}
panels = {
    r["lineage"]: set(r["genes"].split("|")) for r in read(ROOT / "reference_atlas/names/major.tsv")
}
anchors = {r["lineage"]: set(r["anchors"].split("|")) for r in read(H / "anchors.tsv")}
assert panels.keys() == anchors.keys() == LINE.keys() and len(panels) == 33
assert all(anchors[k] <= p for k, p in panels.items())
freq = collections.Counter(g for panel in panels.values() for g in panel)


def evaluate(row):
    m = {h[0]: h for h in row["hits"]}
    candidates = []
    for key, panel in panels.items():
        hits = []
        for g in sorted(panel & m.keys()):
            gene, score, pct, other, delta, negq, avg, rest, n, nr = m[g]
            # Retain positive rank shifts with a nontrivial difference in detection or abundance.
            if (pct - other < 4 and pct < 1.5 * other) or score < 0.08:
                continue
            value = math.log1p(min(score, 6)) * math.sqrt((pct - other) / 100) / math.sqrt(freq[g])
            hits.append((value, g))
        hits.sort(reverse=True)
        detected = [g for _, g in hits]
        unique = [g for g in detected if freq[g] == 1]
        core = [g for g in detected if g in anchors[key]]
        if len(hits) < 2 or not unique or not core:
            continue
        # One anchor plus up to three additional markers. No duplicated anchor.
        ordered = [core[0]] + [g for g in detected if g != core[0]]
        rank = dict((g, s) for s, g in hits)
        terms = [rank[g] for g in ordered[:4]]
        val = sum(w * v for w, v in zip((0.40, 0.26, 0.20, 0.14), terms))
        hits_good = [
            g for g in detected if m[g][2] >= 10 and m[g][2] - m[g][3] >= 5 and m[g][1] >= 0.15
        ]
        anchors_good = [g for g in hits_good if g in core]
        unique_good = [g for g in hits_good if g in unique]
        score = dict(
            lineage=LINE[key],
            hits=len(detected),
            core="|".join(core),
            unique=len(unique),
            support="|".join(ordered[:5]),
            score=round(val, 6),
            good=len(hits_good),
            anchors_good=len(anchors_good),
            unique_good=len(unique_good),
        )
        candidates.append(score)
    candidates.sort(key=lambda x: (-x["score"], x["lineage"]))
    return candidates


def classify(row, candidates):
    blank = dict(
        lineage="",
        support="",
        score=0,
        core="",
        unique=0,
        good=0,
        unique_good=0,
        anchors_good=0,
        hits=0,
    )
    best, other = (candidates + [blank, blank])[:2]
    ratio = other["score"] / best["score"] if best["score"] else 0
    strength = "weak" if candidates else "none"
    if (
        row["n"] >= 20
        and best["score"] >= 0.08
        and best["good"] >= 2
        and best["unique_good"] >= 1
        and best["anchors_good"] >= 1
        and ratio < 0.80
    ):
        strength = "moderate"
        if (
            row["n"] >= 50
            and best["score"] >= 0.18
            and best["good"] >= 3
            and best["unique_good"] >= 2
            and best["anchors_good"] >= 2
            and ratio < 0.6
        ):
            strength = "strong"
    # Elevated markers alone can describe a state rather than broad identity in restricted studies.
    # Check detection of anchors across all panels (whether differentially expressed or not).
    absolute = row["absolute"]
    detect = {
        LINE[k]: sorted([(absolute[g], g) for g in core if g in absolute], reverse=True)
        for k, core in anchors.items()
    }
    third = {key: values[2][0] if len(values) >= 3 else 0.0 for key, values in detect.items()}
    own = third.get(best["lineage"], 0)
    alt = max((k for k in third if k != best["lineage"]), key=third.get)
    competing = bool(candidates) and third[alt] >= 20 and own < 0.8 * third[alt]
    if (
        best["lineage"] in (LINE["NK"], LINE["ILC"])
        and sum(absolute.get(g, 0) >= 20 for g in ["CD3D", "CD3E", "CD3G"]) >= 2
    ):
        alt = LINE["T"]
        competing = True
    if competing:
        strength = "weak"
    if row["tested"] == 0:
        flag = "not_testable"
    elif not candidates:
        flag = "insufficient_markers"
    elif competing:
        flag = "competing_detection"
    elif ratio >= 0.8:
        flag = "competing"
    elif row["n"] < 20:
        flag = "small_cluster"
    elif strength == "weak":
        flag = "limited_support"
    elif ratio >= 0.6:
        flag = "secondary_signal"
    else:
        flag = "supported"
    return dict(
        id=row["id"],
        code=row["code"],
        n=row["n"],
        top_markers=row["top_markers"],
        lineage=best["lineage"],
        support=best["support"],
        runner_up=other["lineage"],
        runner_support=other["support"],
        strength=strength,
        flag=flag,
        score=best["score"],
        runner_score=other["score"],
        runner_ratio=round(ratio, 5),
        core=best["core"],
        hits=best["hits"],
        unique=best["unique"],
        eligible_genes=row["eligible"],
        tested_genes=row["tested"],
        covered_panel_genes=row["covered"],
        detection_competitor=alt if competing else "",
        detection_markers="|".join(g for p, g in detect[alt][:3] if p >= 20) if competing else "",
        detection_pct="|".join(str(round(p, 2)) for p, g in detect[alt][:3] if p >= 20)
        if competing
        else "",
    )


if __name__ == "__main__":
    rows = json.loads((H / "evidence.json").read_text())
    results = []
    details = []
    ranked = []
    for row in rows:
        choices = evaluate(row)
        rec = classify(row, choices)
        results.append(rec)
        for j, x in enumerate(choices):
            ranked.append(dict(id=row["id"], code=row["code"], n=row["n"], rank=j + 1, **x))
        keep = set((rec["support"] + "|" + rec["runner_support"]).split("|"))
        for g, s, p, p2, d, lq, mean, other, n, nr in row["hits"]:
            if g in keep:
                details.append(
                    dict(
                        id=row["id"],
                        code=row["code"],
                        gene=g,
                        n=int(n),
                        n_rest=int(nr),
                        detected_pct=p,
                        rest_pct=p2,
                        mean=mean,
                        rest=other,
                        delta=d,
                        score=s,
                        neg_log10_BH_q=lq,
                    )
                )
    assert len(results) == 5210 and sum(r["n"] for r in results) == 23031807
    write("clusters.tsv", results)
    write("candidates.tsv", ranked)
    write("support.tsv", details)
    print(collections.Counter(r["strength"] for r in results))
    print(collections.Counter(r["flag"] for r in results))
