"""Build a static intersection index and four tables. No pooling or refits."""

from collections import Counter
import csv
from hashlib import sha256
import gzip
import json
from pathlib import Path
import re
import sys
from urllib.parse import urlencode

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
sys.path.insert(0, str(D.parent))
import agreement348 as A


def source(m):
    # Read the original spelling and columns from the actual fitted table.
    where = (
        "study_models/clinical/tests"
        if m["paired"]
        else "single_cell/donors/tests"
        if m["cell"] == "PI16"
        else "cellular_landscape/differential/tests"
    )
    lab = {}
    with gzip.open(ROOT / where / (m["key"] + ".de.tsv.gz"), "rt") as f:
        for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            key = r["gene"].upper()
            assert re.fullmatch(r"[A-Z0-9][A-Z0-9._-]{0,59}", key) and key not in lab
            vals = {
                k: float(r[z])
                for k, z in zip(
                    ("effect", "lo", "hi", "p", "q"),
                    ("logFC", "CI.L", "CI.R", "P.Value", "adj.P.Val"),
                )
            }
            lab[key] = dict(gene=key, original=r["gene"], status="tested", **vals)
    assert len(lab) == m["genes"]
    return lab


def comparison(disease, cell):
    key = A._pair(disease, cell)
    models = A._models(disease, cell)
    raw = list(map(source, models))
    union = sorted(set(raw[0]) | set(raw[1]))
    common = set(raw[0]) & set(raw[1])
    sel = {k: [] for k in A.CRITERIA}
    directions = Counter()
    up = Counter()
    records = []
    for gene in union:
        live = A.S.query(disease, gene, cell)["rows"]
        assert [m["key"] for m in live] == [m["key"] for m in models]
        direction, q, p = A._flags(live)
        both = gene in common
        same = direction in ("up", "down")
        assert (direction != "untested") == both and (not q or p)
        directions[direction] += 1
        for k, selected in [("q", q), ("p", p), ("p_only", p and not q), ("same", same)]:
            if selected:
                # Weaker of the two per-model criteria first, then symbol. No combined statistic.
                score = 0.0 if k == "same" else max(s["q" if k == "q" else "p"] for s in live)
                sel[k].append((score, gene))
                up[k] += int(direction == "up")
        row = dict(
            gene=gene,
            disease=disease,
            tissue="skin",
            cell=cell,
            population=models[0]["population"],
            clusters=models[0]["clusters"],
            group_1=models[0]["case"],
            group_2=models[0]["ref"],
            design=models[0]["design"],
            effect_unit=models[0]["scale"],
            test_unit="donor",
            common=int(both),
            direction=direction,
            concordant=int(same),
            passes_q=int(q) if both else "",
            passes_p=int(p) if both else "",
            p_only=int(p and not q) if both else "",
        )
        for i, (r, source_rows) in enumerate(zip(live, raw), 1):
            orig = source_rows.get(gene)
            assert (r["status"] == "tested") == (orig is not None)
            for k in ("effect", "lo", "hi", "p", "q"):
                assert r[k] == (orig[k] if orig else None)
            assert r["url"] == r["model_url"] + "&" + urlencode({"gene": gene})
            fields = dict(
                project=r["project"],
                model=r["key"],
                source=r["source"],
                symbol=orig["original"] if orig else "",
                status=r["status"],
                model_n1=r["n1"],
                model_n2=r["n2"],
                model_donors=r["donors"],
                test_n1=r["test_n1"],
                test_n2=r["test_n2"],
                adjustment=r["adjustment"],
                bh_tests=r["genes"],
                effect=r["effect"],
                lo=r["lo"],
                hi=r["hi"],
                p=r["p"],
                q=r["q"],
                url=r["url"],
                geo=r["source_url"],
            )
            row.update({f"{k}_{i}": v for k, v in fields.items()})
        records.append(row)
    ranked = {k: [g for score, g in sorted(v)] for k, v in sel.items()}
    counts = dict(
        union=len(union),
        common=len(common),
        concordant=len(ranked["same"]),
        only_1=len(raw[0]) - len(common),
        only_2=len(raw[1]) - len(common),
        opposite=directions["opposite"],
        zero=directions["zero"],
        n_q=len(ranked["q"]),
        n_p=len(ranked["p"]),
        n_added_p=len(ranked["p_only"]),
    )
    assert counts["n_p"] == counts["n_q"] + counts["n_added_p"]
    assert counts["common"] == counts["concordant"] + counts["opposite"] + counts["zero"]
    path = D / f"HiMOHub_agreement_{key}.tsv"
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=records[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)
    print(key, counts, dict(up), flush=True)
    return dict(
        models=models,
        counts=counts,
        lists=ranked,
        up={k: up[k] for k in sel},
        bytes=path.stat().st_size,
        sha256=sha256(path.read_bytes()).hexdigest(),
    )


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    # Cross-check the study catalogue, selected atlas rows and original GEO arms.
    from coverage342.audit import main as check

    check(write=False)
    data = {
        "format": 1,
        "cutoff": A.CUTOFF,
        "pairs": {A._pair(*pair): comparison(*pair) for pair in A.PAIRS},
    }
    raw = json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False).encode()
    A.INDEX.write_bytes(gzip.compress(raw, mtime=0))


if __name__ == "__main__":
    main()
