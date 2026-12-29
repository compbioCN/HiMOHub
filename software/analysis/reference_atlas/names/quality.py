"""Check naming consistency and report sensitivity to withholding label hints."""

from pathlib import Path
from collections import defaultdict, Counter
import argparse, csv, gzip
import numpy as np

if __package__:
    from .subtypes import HERE, read_input, score_all, write_tsv, read_panels, major, CORRECTIONS
else:
    from subtypes import HERE, read_input, score_all, write_tsv, read_panels, major, CORRECTIONS


def tab(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(src, dst):
    genes, keys, refs, m, d = read_input(src)
    index = {g: j for j, g in enumerate(genes)}
    panels = read_panels(index)
    by_id = {r.id: r for values in panels.values() for r in values}
    primary = tab(dst / "subtypes.tsv")
    ev = tab(dst / "evidence.tsv")
    state = tab(dst / "state_support.tsv")
    bylin = defaultdict(list)
    blind, bev, _ = score_all(genes, keys, refs, m, d, True)
    if not len(primary) == len(ev) == len(keys):
        raise ValueError("Unexpected subtype row count")
    sensitivity = []
    names = Counter()
    for i, ((cid, lin), v, row, p, b, bp) in enumerate(zip(keys, refs, primary, ev, blind, bev)):
        if (cid, lin) != (row["cluster"], row["lineage"]) or (cid, lin) != (
            p["cluster"],
            p["lineage"],
        ):
            raise ValueError("Unexpected annotation order")
        if int(p["profiles"]) != v.n or int(p["nuclei"]) != v.nuclei or int(p["cells"]) != v.cells:
            raise ValueError("Profile count mismatch")
        markers = [s for s in row["markers"].split("|") if s]
        if markers:
            if not row["name"].startswith(markers[0] + "+") and not row["name"].startswith(
                markers[0] + " "
            ):
                raise ValueError("Name and marker disagree " + row["name"])
            if any(m[i, index[g]] <= 0 or d[i, index[g]] < 0.0149999 for g in markers):
                raise ValueError("Unsupported marker in " + cid)
        if p["panel"]:
            panel = by_id[p["panel"]]
            allowed = set(panel.genes)
            if p["display_state"]:
                state_panel = by_id[p["display_state"]]
                allowed.update(state_panel.genes)
                if index[markers[0]] not in state_panel.anchors:
                    raise ValueError("Unanchored state " + cid)
            if (
                index[p["identity_marker"]] not in panel.anchors
                or not {index[g] for g in markers} <= allowed
            ):
                raise ValueError("Invalid panel markers in " + cid)
            if len(markers) < 2 or row["confidence"] == "low":
                raise ValueError("Insufficient markers in " + cid)
        elif row["confidence"] != "low":
            raise ValueError("Missing panel for " + cid)
        sensitivity.append(
            dict(
                cluster=cid,
                lineage=lin,
                name=row["name"],
                panel=p["panel"],
                blind_name=b["name"],
                blind_panel=bp["panel"],
                same_panel=int(bool(p["panel"]) and p["panel"] == bp["panel"]),
                same_name=int(row["name"] == b["name"]),
            )
        )
        bylin[lin].append(i)
        names[lin, row["name"]] += 1
    if len(bylin) > 1:
        bylin["All"] = list(range(len(primary)))

    def count(ix, selected):
        return sum(bool(selected(i)) for i in ix)

    summary = []
    for lin, ix in bylin.items():
        summary.append(
            dict(
                lineage=lin,
                clusters=len(ix),
                profiles=sum(refs[i].n for i in ix),
                cells=sum(refs[i].cells for i in ix),
                nuclei=sum(refs[i].nuclei for i in ix),
                unknown_mode=sum(refs[i].n - refs[i].cells - refs[i].nuclei for i in ix),
                unpartitioned_slots=count(ix, lambda i: ev[i]["pooled_slot"] == "1"),
                unpartitioned_profiles=sum(refs[i].n for i in ix if ev[i]["pooled_slot"] == "1"),
                distinct_display_names=len({primary[i]["name"] for i in ix}),
                distinct_panels=len({ev[i]["panel"] for i in ix if ev[i]["panel"]}),
                marker_named=count(ix, lambda i: primary[i]["markers"]),
                subtyped_clusters=count(ix, lambda i: ev[i]["panel"]),
                subtyped_profiles=sum(refs[i].n for i in ix if ev[i]["panel"]),
                high=count(ix, lambda i: primary[i]["confidence"] == "high"),
                moderate=count(ix, lambda i: primary[i]["confidence"] == "moderate"),
                broad_only=count(ix, lambda i: primary[i]["confidence"] == "low"),
                retained_panel_blind=count(ix, lambda i: sensitivity[i]["same_panel"]),
                retained_name_blind=count(ix, lambda i: sensitivity[i]["same_name"]),
            )
        )
    keys_seen = set(keys)
    if any((r["cluster"], r["lineage"]) not in keys_seen for r in state):
        raise ValueError("Unexpected cross-lineage state")
    write_tsv(dst / "annotation_qc.tsv", summary)
    write_tsv(dst / "sensitivity.tsv", sensitivity)
    counts = Counter()
    reviewed = {r["cluster"] for r in ev if r["lineage_review"] == "1"}
    conflict = Counter()
    with gzip.open(src / "original.tsv.gz", "rt") as fp:
        for r in csv.DictReader(fp, delimiter="\t"):
            key = (r.get("project", ""), r["mode"], r["label"], r["lineage"])
            counts[key] += int(r["cells"])
            if r["cluster"] in reviewed:
                conflict[(r["cluster"], r["tissue"]) + key] += int(r["cells"])
    source = []
    for (project, mode, label, lin), n in sorted(counts.items()):
        origin = major(label)
        source.append(
            dict(
                project=project,
                mode=mode,
                source_label=label,
                mapped=origin,
                after_review=CORRECTIONS.get((project, label), origin),
                final_lineage=lin,
                profiles=n,
            )
        )
    if sum(counts.values()) != sum(v.n for v in refs):
        raise ValueError("Source count mismatch")
    write_tsv(dst / "observed_aliases.tsv", source)
    notes = []
    for (cid, tissue, project, mode, label, lin), n in sorted(
        conflict.items(), key=lambda pair: (pair[0][0], -pair[1], pair[0])
    ):
        origin = major(label)
        notes.append(
            dict(
                cluster=cid,
                lineage=lin,
                project=project,
                mode=mode,
                tissue=tissue,
                source_label=label,
                mapped=origin,
                after_review=CORRECTIONS.get((project, label), origin),
                profiles=n,
            )
        )
    write_tsv(
        dst / "lineage_review.tsv",
        notes,
        "cluster lineage project mode tissue source_label mapped after_review profiles".split(),
    )
    print(summary[-1])
    print(len(state), "state matches across", len({r["cluster"] for r in state}), "clusters")


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--source", type=Path, default=HERE.parent / "clusters")
    a.add_argument("--output", type=Path, default=HERE)
    args = a.parse_args()
    check(args.source, args.output)
