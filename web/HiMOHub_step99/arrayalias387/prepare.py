"""Build a restricted copy of the audited atlas vocabulary and source coverage."""

import csv, json, re
from collections import Counter
from pathlib import Path

D = Path(__file__).resolve().parent


def read(name):
    return json.loads((D / name).read_text())


def write(name, data):
    (D / name).write_text(
        json.dumps(data, sort_keys=True, ensure_ascii=False, separators=(",", ":")) + "\n"
    )


def main():
    ref = read("vocabulary.json")
    groups = {
        term: r["genes"] + ([r["other"]] if "other" in r else [])
        for r in ref["groups"]
        for term in r["terms"]
    }
    aliases = {**ref["registered"], **ref["legacy"]}
    # Shared aliases have to be chosen explicitly even when only one owner
    # has an expression row. Preserve source IDs with identical spellings.
    assert set(ref["rejected"]) == {"PD-1", "PD1", "CD20", "CD25"}
    for k in ["PD-1", "PD1", "CD20", "CD25", "IL-7"]:
        first = aliases.pop(k, "IL7")
        groups[k] = [first] + sorted(set(ref["owners"][k]) - {first})
        assert len(groups[k]) > 1
    groups["PD 1"] = list(dict.fromkeys(groups["PD-1"] + groups["PD1"]))
    assert aliases.pop("PD 1") == "PDCD1"
    assert len(aliases) == 275 and len(groups) == 54 and not (aliases.keys() & groups.keys())
    assert all(not (set(ref["owners"].get(k, [])) - {g}) for k, g in aliases.items())
    display = {g: v[0] for g, v in ref["links"].items() if g != v[0]}
    write("terms.json", dict(alias=aliases, groups=groups, display=display))
    codes = {
        **{g: r["id"] for g, r in ref["official"].items()},
        **{g: r[1] for g, r in ref["links"].items()},
    }

    def label(g):
        return ref["links"].get(g, [g])[0]

    def proof(term, g):
        if term in groups:
            return "explicit selection"
        if term in ref["registered"]:
            return "S374 reviewed"
        if term in ref["owners"]:
            return "NCBI synonym"
        if term == "CD11C":
            return "NCBI Protein P20702"

        def compact(s):
            return re.sub(
                r"[- ]",
                "",
                s.replace("Α", "ALPHA")
                .replace("Β", "BETA")
                .replace("Γ", "GAMMA")
                .replace("INTERFERON", "IFN"),
            )

        names = ref["official"][g]
        assert compact(term) in {compact(a) for a in [g, names["label"], *names["synonyms"]]}, (
            term,
            g,
        )
        return "S374 exact variant"

    with (D / "evidence.tsv").open("w") as f:
        print("term", "symbol", "basis", "source", sep="\t", file=f)
        for k in sorted(aliases.keys() | groups.keys()):
            for g in [aliases[k]] if k in aliases else groups[k]:
                url = "https://www.ncbi.nlm.nih.gov/" + (
                    "protein/P20702" if k == "CD11C" else "gene/" + codes[g]
                )
                print(k, label(g), proof(k, g), url, sep="\t", file=f)
    coverage = read("coverage.json")["rows"]
    all_genes = sorted(set(aliases.values()) | {g for gs in groups.values() for g in gs})
    fingerprints = {}
    screens = {}
    for k, row in coverage.items():
        assert row["fingerprint"]
        pattern = tuple(sorted(row["valid"]))
        assert all(g in all_genes for g in pattern)
        cid = screens.setdefault(pattern, len(screens))
        fingerprints[k] = [row["idx"], row["fingerprint"], cid, row["protected"]]
    write("index.json", dict(keys=fingerprints, classes=list(screens)))
    print(len(fingerprints), "source matrices", len(screens), "distinct panels")
    print(
        len(aliases), "exact terms", len(set(aliases.values())), "symbols", len(groups), "choices"
    )
    for term in ["CD45", "IL-6", "TNF-Α", "IFNΓ", "IL-1Β", "IL8", "PD-1", "IL-7"]:
        targets = [aliases[term]] if term in aliases else groups[term]
        counts = Counter(
            "native"
            if term in r["protected"]
            else "available"
            if any(g in r["valid"] for g in targets)
            else "absent"
            for r in coverage.values()
        )
        print(term, counts)


if __name__ == "__main__":
    main()
