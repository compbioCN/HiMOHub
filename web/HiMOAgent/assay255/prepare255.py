"""Freeze public design fields only where the probe is in the measured matrix."""

import csv, json, gzip, hashlib, re
from collections import Counter
from pathlib import Path

D = Path(__file__).resolve().parent
W = D.parents[1]
RAW = W / "microarrays/maps"
NATIVE = W / "literature_search/arrays/data"
REGISTER = D.parent / "provenance244/public/microarray_provenance.tsv"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    with p.open(encoding="utf-8-sig") as f:
        yield from csv.DictReader(f, delimiter="\t")


def run():
    cards = {}
    sources = {r["name"]: r for r in read(RAW / "references.tsv")}
    for reg in read(REGISTER):
        g, k, idx = reg["platform"], reg["matrix_key"], reg["index"]
        if g not in {"GPL19162", "GPL35323", "GPL20111", "GPL19978"}:
            continue
        assert reg["gene_coverage"] == "Original targets only"
        meta = sources[g]
        path = RAW / "raw" / meta["snapshot"]
        assert sha(path) == meta["sha256"] and meta["url"] == reg["annotation_url"]
        with gzip.open(path, "rt") as f:
            records = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
        platform = {a["ID"]: a for a in records}
        assert len(platform) == len(records)
        native = NATIVE / (k + ".targets.gz")
        with gzip.open(native, "rt") as f:
            rows = [l.rstrip("\n").split("\t") for l in f]
        assert len(rows) == int(reg["named_target_rows"]) == int(reg["source_rows"])
        assert len(rows) == len({x.upper() for x, v in rows}) == len({x.upper() for v, x in rows})
        assert (
            hashlib.sha256("".join(i + "\t\n" for i, t in rows).encode()).hexdigest()
            == reg["original_labels_sha256"]
        )
        data = []
        example = []
        pools = Counter()
        if g == "GPL19162":
            fields = ["source", "target", "taqman"]
        elif g == "GPL19978":
            fields = ["source", "target"]
        else:
            fields = ["source"]
        for j, (i, t) in enumerate(rows, 1):
            r = platform[i]
            base = dict(pos=j, source=i, target=t)
            if g == "GPL19162":
                assert r["miRNA"] == r["miRNA_ID"] == t and re.fullmatch(
                    "[0-9]{6}", r["TaqMan_Assay_ID"]
                )
                assert i.endswith("_" + r["TaqMan_Assay_ID"])
                pool = r["RT_Pre-Amp_Pool"]
                pools[pool or "unlisted"] += 1
                base.update(taqman=r["TaqMan_Assay_ID"], pool=pool)
            elif g == "GPL19978":
                assert (
                    r["circRNA"] == r["SPOT_ID"] == t
                    and r["BUILD"] == "HG19"
                    and r["PROBE_TYPE"] == "circRNA"
                )
                base.update(build=r["BUILD"], probe_type=r["PROBE_TYPE"])
            else:
                assert i == t == r["miRNA_ID"]
            data.append(base)
        if g == "GPL19162":
            assert len({x["taqman"] for x in data}) == 600 and pools == Counter(
                A=338, B=258, unlisted=4
            )
            example = ["000377", "002307", "hsa-miR-155", "U6 rRNA"]
        elif g == "GPL19978":
            example = [data[0]["target"], data[1]["source"]]
        else:
            example = [
                t
                for t in (
                    "hsa-let-7a-5p",
                    "hsa-let-7a",
                    "hsa-miR-155-5p",
                    "hsa-miR-155",
                    "hsa-miR-21",
                    "hsa-miR-21-5p",
                )
                if t in platform and any(x["source"] == t for x in data)
            ][:3]
        if len(example) < 2:
            example = [x["source"] for x in data[:2]]
        assert all(any(x[q] == v for x in data for q in fields) for v in example)
        labels = {
            "GPL19162": "ID | miRNA | miRNA_ID | TaqMan_Assay_ID | RT_Pre-Amp_Pool",
            "GPL19978": "ID | circRNA | SPOT_ID | PROBE_TYPE | BUILD",
        }
        cards[idx] = dict(
            idx=int(idx),
            key=k,
            platform=g,
            project=reg["project"],
            total=len(data),
            study_url=reg["study_url"],
            platform_url=meta["url"],
            platform_sha256=meta["sha256"],
            matrix_order_sha256=reg["original_labels_sha256"],
            native_targets_sha256=sha(native),
            source_fields=labels.get(g, "ID | miRNA_ID"),
            fields=fields,
            kinds=dict(sorted(pools.items())),
            scopes={},
            counts=dict(probes=len(data), targets=len(data)),
            examples=example,
        )
        dest = D / (idx + ".json.gz")
        dest.write_bytes(
            gzip.compress(
                json.dumps(data, separators=(",", ":")).encode(), compresslevel=7, mtime=0
            )
        )
        cards[idx]["artifact_sha256"] = sha(dest)
        print(g, k, len(data), "/", len(records), example, pools)
    assert set(cards) == {"1464", "1151", "1377", "1110"}
    (D / "cards.json").write_text(json.dumps(cards, indent=2) + "\n")


if __name__ == "__main__":
    run()
