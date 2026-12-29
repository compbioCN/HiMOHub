"""Build only changed matrices. Reuse the production median and score calculations."""

import csv, gzip, json, re, sys, warnings, hashlib
from collections import defaultdict, Counter
from pathlib import Path
import numpy as np

P = Path(__file__).resolve().parent
ROOT = P.parents[1]
OLD = ROOT / "HiMOHub_step59"
S = ROOT / "HiMOHub_step30/bulk31/sources"
sys.path[:0] = [str(OLD / "maps"), str(OLD), str(ROOT / "HiMOHub_step30/multi31/deps")]
import reference as ref, build_arrays as builder, xlrd

builder.OUT = P / "data"
builder.M = P / "maps"


def read(path):
    return json.loads(path.read_text())


def rows(file):
    with file.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def dump(file, data):
    with file.open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def platform(file):
    with gzip.open(file, "rt") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                break
        for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            if r["ID"].startswith("!"):
                break
            yield r


# Validate OMIX measurements and probe sequences directly against the public spreadsheet.
def omix():
    k = "m1509_1f4a4a029353"
    with (ROOT / "HiMOHub_phase1/tables/file_index.tsv").open() as f:
        filename = next(
            line.strip().split("\t")[-1] for line in f if line.startswith("1f4a4a029353")
        )
    assert (
        hashlib.sha256(Path(filename).read_bytes()).hexdigest()
        == "b51c910c0ac39492dc1f983be4efa5c7ff1e5ab93304bacfd284be76ad6148ea"
    )
    t = xlrd.open_workbook(filename).sheet_by_index(0)
    assert t.cell_value(33, 23) == "Sequence" and t.cell_value(33, 15) == "GeneSymbol"
    a = np.load(S / (k + ".npy"))
    names = [x.strip() for x in (S / (k + ".txt")).read_text().splitlines()]
    matches = defaultdict(list)
    for i in range(34, t.nrows):
        matches[t.cell_value(i, 0)].append(i)
    seqs = {r["ID"]: r["SEQUENCE"] for r in ref.open_gz("GPL16956")}
    valid = {}
    for n, x in zip(names, a):
        rows = matches[n]
        assert rows and all(np.allclose(t.row_values(j)[7:13], x, rtol=1e-6) for j in rows)
        if all(
            t.cell_value(j, 23).strip().upper() == seqs.get(n) and not t.cell_value(j, 22)
            for j in rows
        ):
            valid[n] = set(filter(bool, (ref.byname(str(t.cell_value(j, 15))) for j in rows)))
    print("OMIX verified", len(names), "same exact sequence and no Xhyb", len(valid))
    return valid


def gencode():
    matches = defaultdict(set)
    names = defaultdict(set)
    plus = set()
    with gzip.open(P / "matched.tsv.gz", "rt") as f:
        for x in f:
            p, s, h = x.rstrip().split("\t")
            tr, g, _, _, _, symbol, *_ = h.split("|")
            matches[p].add(g)
            names[g].add(symbol)
            if s == "+":
                plus.add(p)
    out = {}
    evidence = {}
    for p, gs in matches.items():
        if len(gs) != 1 or p not in plus:
            continue
        g = next(iter(gs))
        symbols = names[g]
        direct = ref.byens(g)
        if len(symbols) != 1:
            continue
        name = ref.byname(next(iter(symbols)))
        if direct and name and direct != name:
            continue
        if direct or name:
            out[p] = direct or name
            evidence[p] = g
    print("Full-length unique target", len(out))
    return out, evidence


def image_clones():
    # GPL9335's LocusId is a serial number, so use only an exact clone + accession + NCBI-approved symbol.
    clones = defaultdict(dict)

    def put(name, accessions, g, src):
        if re.fullmatch("IMAGE:[0-9]+", name) and g:
            clones[name].setdefault(g, defaultdict(set))[src].update(accessions)

    for r in platform(P / "GPL9335_family.soft.gz"):
        if r["ID"] == r["CLONE_ID"]:
            put(r["ID"], [r["GB_ACC"]], ref.byname(r["Gene Symbol"]), "GPL9335")
    for r in platform(ref.raw / "GPL284.annot.gz"):
        put(
            r["Platform_CLONEID"],
            r["GenBank Accession"].split("///"),
            ref.entrez(r["Gene ID"]),
            "GPL284",
        )
    for r in ref.open_gz("GPL15458"):
        if r["ORGANISM"] == "Homo sapiens":
            put(
                r["CLONE_ID"],
                [],
                ref.entrez(r["Composite Element Database Entry[Geneid (Locusid)]"]),
                "GPL15458",
            )
    out = {}
    evidence = {}
    for gpl in ("GPL2649", "GPL2831", "GPL2832", "GPL3002", "GPL3003", "GPL3007", "GPL3038"):
        out[gpl] = {}
        evidence[gpl] = {}
        for r in ref.open_gz(gpl):
            c = r["SPOT_ID"]
            pool = clones.get(c, {})
            if len(pool) != 1 or r["CONTROL"]:
                continue
            gene, refs = next(iter(pool.items()))
            gb = set(r["GB_LIST"].split(",")) - {""}
            cross = sorted(set().union(*refs.values()) & gb)
            if not cross:
                continue
            out[gpl][r["ID"]] = gene
            evidence[gpl][r["ID"]] = "|".join([c, ",".join(cross), ",".join(sorted(refs))])
        print(gpl, len(out[gpl]))
    return out, evidence


def main():
    warnings.simplefilter("ignore", RuntimeWarning)
    a = read(OLD / "arrays.json")
    catalog = builder.catalog()
    changes = {}
    records = rows(OLD / "maps/matrix_audit.tsv")
    targets, evidence = gencode()
    valid = omix()
    clones, ce = image_clones()
    with gzip.open(P / "maps/new_targets.tsv.gz", "wt") as log:
        log.write("key\tsource_id\tsymbol\tevidence\n")
        for r in records:
            k = r["key"]
            g = r["lookup"]
            if g not in clones and g not in ("GPL16956", "GPL21827", "GPL18564"):
                continue
            if r["kind"] != "source":
                continue
            ids = [x.split("\t")[0] for x in (S / (k + ".txt")).read_text().splitlines()]
            old = [""] * len(ids)
            if a[k]["mapped_genes"]:
                with gzip.open(OLD / "data" / (k + ".symbols.gz"), "rt") as f:
                    old = f.read().splitlines()
            new = old.copy()
            assert len(old) == len(ids)
            for i, id in enumerate(ids):
                if old[i]:
                    continue
                if g in clones:
                    sym = clones[g].get(id, "")
                    src = ce[g].get(id, "")
                else:
                    sym = targets.get(id, "")
                    src = evidence.get(id, "")
                    if int(r["idx"]) == 1509 and (id not in valid or valid[id] - {sym}):
                        continue
                if sym:
                    new[i] = sym
                    log.write(f"{k}\t{id}\t{sym}\t{src}\n")
            if old == new:
                continue
            name = k + ".tsv.gz"
            with gzip.open(P / "maps" / name, "wt") as f:
                f.writelines(p + "\t" + s + "\n" for p, s in zip(ids, new))
            v = builder.one((k, catalog[k], name))
            a[k] = v
            m = v["mapped_probes"]
            t = v["features"]
            if g in clones:
                basis = "Original GB_LIST mapping supplemented by concordant IMAGE clone and GenBank accession matches to GPL9335 or GPL284. Conflicting clone assignments excluded."
                limitations = "Clone annotations reflect historical records. Only resolved probes contribute to gene summaries."
                source = g + " + IMAGE / GenBank"
            else:
                basis = "Full probe match to a single GENCODE v48 human gene across both orientations, requiring a sense-strand hit and a current NCBI human gene symbol."
                limitations = "Exact transcript matches only. Intronic or tiling signals may lack a transcript match. Transcript specificity does not exclude cross-hybridization."
                source = g + " + GENCODE v48"
                if int(r["idx"]) == 1509:
                    source = "OMIX001151 + GENCODE v48"
                    basis += " OMIX normalized values and sequence rechecked against OMIX001151-02.xls. Excluded Xhyb flags and conflicting current symbols."
                    r["lookup"] = "OMIX001151"
                    r["platform"] = "OMIX001151 lncRNA"
            changes[k] = dict(
                lookup=source, prior=int(r["mapped_rows"]), added=m - int(r["mapped_rows"])
            )
            r.update(
                status="restored" if not int(r["mapped_rows"]) else "extended",
                mapped_rows=m,
                genes=v["mapped_genes"],
                unmapped_rows=t - m,
                mapped_pct=round(m * 100 / t, 2),
                multiple_row_genes=v["multi_probe_genes"],
                basis=basis,
                limitations=limitations,
                low_coverage_reason=limitations if m < t / 2 else "",
                unresolved=t - m,
                no_lookup_key="",
                control_or_crosshyb="",
                known_ambiguous="",
            )
            print(k, m, v["mapped_genes"], round(100 * m / t, 2))
    dump(P / "maps/matrix_audit.tsv", records)
    builder.save(P / "arrays.json", a)
    builder.save(P / "changes.json", changes)


if __name__ == "__main__":
    main()
