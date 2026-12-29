"""Build a read-only exact-token index from public assay design records. Do not open measurements."""

from pathlib import Path
import csv, gzip, hashlib, json, sqlite3
from collections import Counter

ROOT = Path(__file__).resolve().parent
W = ROOT.parents[1]
MAPS = W / "HiMOHub_step59/maps"
NATIVE = W / "HiMOHub_step65/arrays/data"
MATRIX = ROOT.parent / "provenance244/public/microarray_provenance.tsv"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8-sig") as f:
        yield from csv.DictReader(f, delimiter="\t")


def normalize(x):
    x = x.strip()
    return "" if x in ("", "NA", "---", "-", "NULL") else x


def parse(g, r, target):
    name = r["ID"]
    tokens = {(name.upper(), "source")}

    def add(value, field):
        if value:
            tokens.add((value.upper(), field))

    add(target, "target")
    if g == "GPL22462":
        family, region, alias, accession, kind, spot = map(
            normalize,
            [
                r["family"],
                r["functional_region"],
                r["ALIAS"],
                r["GB_LIST"],
                r["repertoire"],
                r["SPOT_ID"],
            ],
        )
        assert target == " / ".join(dict.fromkeys(v for v in (family, region) if v))
        for part in alias.split(","):
            add(part.strip(), "alias")
        for part in accession.split(","):
            add(part.strip(), "accession")
        add(family, "family")
        add(region, "region")
        add(spot, "spot")
        return (name, target, alias, accession, kind, "", "", spot, "", family, region), tokens
    assert g == "GPL21572"
    accession, accession_id, kind, species, mirna = map(
        normalize,
        [
            r["Accession"],
            r["Accession_ID"],
            r["Sequence Type"],
            r["Species Scientific Name"],
            r["miRNA_ID"],
        ],
    )
    assert target == r["Transcript ID(Array Design)"]
    add(accession, "accession")
    add(accession_id, "accession")
    add(mirna, "mirna")
    scope = (
        "control"
        if kind in ("Affymetrix Control Sequence", "Spike-in controls")
        else "human"
        if species == "Homo sapiens"
        else "other"
        if species
        else "unknown"
    )
    return (name, target, "", accession, kind, species, scope, "", accession_id, "", ""), tokens


def make(db):
    db.executescript("""
    PRAGMA temp_store=MEMORY;
    PRAGMA cache_size=-65536;
    CREATE TABLE probes(idx INTEGER, pos INTEGER, source TEXT, target TEXT, alias TEXT, accession TEXT,
                       kind TEXT, species TEXT, scope TEXT, spot TEXT, accession_id TEXT, family TEXT, region TEXT,
                       mirna TEXT, PRIMARY KEY(idx,pos)) WITHOUT ROWID;
    CREATE TABLE words(idx INTEGER, token TEXT, pos INTEGER, field TEXT, PRIMARY KEY(idx,token,pos,field)) WITHOUT ROWID;
    CREATE TABLE cards(idx INTEGER PRIMARY KEY, key TEXT, spec TEXT);
    """)
    matrices = {
        r["matrix_key"]: r for r in table(MATRIX) if r["platform"] in ("GPL22462", "GPL21572")
    }
    assert set(matrices) == {"m871_27d59056381b", "m872_a7e729199ede", "m912_f7f288ce2c5d"}
    refs = {
        r["name"]: r
        for r in table(MAPS / "references.tsv")
        if r["name"] in ("GPL22462", "GPL21572")
    }
    result = {}
    for g, meta in sorted(refs.items()):
        source = MAPS / "raw" / meta["snapshot"]
        assert digest(source) == meta["sha256"]
        wanted = {}
        totals = {}
        numbers = {}
        for k, r in matrices.items():
            if r["platform"] != g:
                continue
            idx = int(r["index"])
            ordered = hashlib.sha256()
            with gzip.open(NATIVE / (k + ".targets.gz"), "rt") as f:
                for pos, line in enumerate(f, 1):
                    name, target = line.rstrip("\n").split("\t")
                    assert len(name) <= 128
                    ordered.update((name + "\t\n").encode())
                    wanted.setdefault(name, []).append((idx, pos, target))
            assert (
                pos == int(r["source_rows"]) and ordered.hexdigest() == r["original_labels_sha256"]
            )
            assert r["annotation_url"] == meta["url"]
            totals[idx] = dict(
                key=k,
                idx=idx,
                project=r["project"],
                platform=g,
                total=pos,
                study_url=r["study_url"],
                platform_url=meta["url"],
                platform_sha256=meta["sha256"],
                matrix_order_sha256=ordered.hexdigest(),
                native_targets_sha256=digest(NATIVE / (k + ".targets.gz")),
                source_fields=r["annotation_fields"],
            )
            numbers[idx] = Counter()
        with gzip.open(source, "rt", errors="strict") as stream:
            record_rows = []
            words = []
            seen = set()

            def flush():
                db.executemany(
                    "INSERT INTO probes VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)", record_rows
                )
                db.executemany("INSERT INTO words VALUES (?,?,?,?)", words)
                record_rows.clear()
                words.clear()

            for r in csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE):
                i = r["ID"]
                if i not in wanted:
                    continue
                assert i not in seen
                seen.add(i)
                for idx, pos, target in wanted[i]:
                    record, tokens = parse(g, r, target)
                    assert all(
                        len(token) <= 128 and token and token.isprintable() for token, _ in tokens
                    )
                    record_rows.append((idx, pos, *record, normalize(r.get("miRNA_ID", ""))))
                    words.extend((idx, t, pos, f) for t, f in sorted(tokens))
                    numbers[idx]["probes"] += 1
                    if record[2]:
                        numbers[idx]["aliases"] += 1
                    if record[3]:
                        numbers[idx]["accessions"] += 1
                    if record[1]:
                        numbers[idx]["targets"] += 1
                    if len(record_rows) >= 4096:
                        flush()
            flush()
            assert seen == set(wanted)
        for idx, card in totals.items():
            counts = numbers[idx]
            assert counts["probes"] == card["total"] and counts["targets"] == int(
                matrices[card["key"]]["named_target_rows"]
            )
            card.update(counts=counts)
            card["kinds"] = dict(
                db.execute(
                    "SELECT kind,count(*) FROM probes WHERE idx=? GROUP BY kind ORDER BY count(*) DESC,kind",
                    (idx,),
                )
            )
            card["scopes"] = dict(
                db.execute(
                    "SELECT scope,count(*) FROM probes WHERE idx=? AND scope<>'' GROUP BY scope ORDER BY scope",
                    (idx,),
                )
            )
            assert "" not in card["kinds"] and "unknown" not in card["scopes"]
            card["fields"] = (
                ["source", "target", "alias", "accession", "family", "region", "spot"]
                if g == "GPL22462"
                else ["source", "target", "accession", "mirna"]
            )
            db.execute(
                "INSERT INTO cards VALUES(?,?,?)",
                (idx, card["key"], json.dumps(card, separators=(",", ":"))),
            )
            result[str(idx)] = card
            print(g, idx, counts, card["kinds"], card["scopes"], flush=True)
        db.commit()
    db.execute("CREATE INDEX scope_rows ON probes(idx,scope,kind,pos)")
    db.execute("CREATE INDEX design_rows ON probes(idx,kind,pos)")
    db.commit()
    assert db.execute("PRAGMA quick_check").fetchone()[0] == "ok"
    return result


def main():
    path = ROOT / "original251.new"
    if path.exists():
        raise ValueError("Previous build remains. Inspect before rebuilding.")
    db = sqlite3.connect(path)
    try:
        cards = make(db)
    finally:
        db.close()
    report = {"sha256": digest(path), "cards": cards, "bytes": path.stat().st_size}
    print("Size", report["bytes"], "SHA", report["sha256"])
    path.replace(ROOT / "original251.sqlite")
    (ROOT / "manifest.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
