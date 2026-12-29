"""Verify platform crosswalks independently of the project/source matrix gene totals."""

from inventory import *
import gzip

raw = here / "raw"


def keys(g, coords=False):
    out = {}
    with gzip.open(raw / (g + ".tsv.gz"), "rt", errors="replace") as f:
        next(f)
        for line in f:
            row = line.split("\t", 7)
            out[row[0]] = row[2:6] if coords else True
    return out


if __name__ == "__main__":
    out = []
    source = list(csv.DictReader(open(here / "rescued.tsv"), delimiter="\t"))
    for g, lookup, reason in [
        ("GPL24324", "GPL23159", "Clariom S. All platform coordinates checked."),
        ("GPL24539", "GPL23126", "Clariom D. Deposited TC IDs are transcript IDs."),
        (
            "GPL17585",
            "GPL17586",
            "HTA 2.0. GEO identifies GPL17586 as alternative transcript version.",
        ),
        ("GPL17586", "GPL17586", "Same-platform transcript IDs before numeric suffix."),
        ("GPL22516", "GPL22517", "OElncRNAs520855F. GEO affiliated probeset edition."),
    ]:
        if lookup == "GPL22517":
            with gzip.open(raw / "GPL22517.csv.gz", "rt") as f:
                tb = {t.split(",", 1)[0].strip('"') for t in f if not t.startswith("#")}
        else:
            tb = keys(lookup, g == "GPL24324")
        if g == "GPL24324":
            official = keys(g, True)
            assert len(official) == len(tb) and all(tb.get(k) == v for k, v in official.items())
            reason += f" {len(tb)} probe IDs shared, seqname/strand/start/stop all identical."
        for r in source:
            if r["g"] != g or int(r["idx"]) == 793:
                continue
            k = r["key"]
            ids, old = before(k)
            ix = [p.split(":")[0] for p in ids] if g == "GPL17586" else ids
            with gzip.open(here / r["file"], "rt") as f:
                syms = [t.rstrip("\n").split("\t")[1] for t in f]
            assert all(p in tb for p, y in zip(ix, syms) if y)
            out.append(
                dict(
                    key=k,
                    project=r["project"],
                    recorded=g,
                    lookup=lookup,
                    features=len(ix),
                    matched_id=sum(t in tb for t in ix),
                    assigned_gene_rows=sum(bool(x) for x in syms),
                    reason=reason,
                )
            )
    tsv("crosscheck", out)
