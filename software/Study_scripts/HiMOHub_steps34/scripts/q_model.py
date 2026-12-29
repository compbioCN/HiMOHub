from pairs import *
import math

G = Path("genetics")


# Preserve source identifiers, mapped gene symbols are optional and unambiguous only.
def maps():
    sy = collections.defaultdict(set)
    for r in rows(F / "genetics/eqtl_index.tsv.gz"):
        if r["gene"]:
            sy[r["ensembl"]].add(r["gene"])
    panel = {
        r["EnsemblGeneID"]: r["Symbol"]
        for r in rows(F / "genetics/coordinates.tsv")
        if r["EnsemblGeneID"].startswith("ENSG")
    }
    sy.update({a: {b} for a, b in panel.items()})
    return {x: next(iter(y)) for x, y in sy.items() if len(y) == 1}, panel


sy, panel = maps()


def leads():
    aud = []
    ch = collections.Counter()
    with gzip.open(G / "lead.tsv.gz", "wt", compresslevel=2) as fo:
        fo.write("archive\tnumber\tensembl\tgene\tvariant\tn\tp\teffect\tse\tp_bonf_gene\n")
        for k in sources:
            for i, r in enumerate(rows(G / (k + "_members.tsv"))):
                if r["complete_range"] != "1" or "cis_qtl_pairs" not in r["name"]:
                    continue
                dst = root / (k + str(i) + ".gz")
                cells = r["name"].split("/")
                status = "no_valid_member"
                if not dst.exists():
                    raise ValueError(dst)
                status = (
                    "CRC_after_repair"
                    if (G / "patches" / (k + str(i) + ".tsv")).exists()
                    else "CRC_pass"
                )
                with gzip.open(dst, "rt") as fd:
                    total, bad, count = map(int, next(fd).split())
                    cols = next(fd).split()
                    ci = cols.index("pval_nominal" if k == "base" else "pval_gi")
                    seen = set()
                    hits = 0
                    n = 0
                    for line in fd:
                        a = line.rstrip().split("\t")
                        gene = a[1]
                        p = float(a[ci])
                        m = int(a[0])
                        adj = min(1, p * m)
                        hits += adj < 0.05
                        n += m
                        assert 0 <= p <= 1 and gene not in seen and m > 0
                        seen.add(gene)
                        ch[k] += 1
                        fo.write(
                            "\t".join(
                                [
                                    k,
                                    str(i),
                                    gene,
                                    sy.get(gene, ""),
                                    a[2],
                                    a[0],
                                    *a[ci : ci + 3],
                                    str(adj),
                                ]
                            )
                            + "\n"
                        )
                assert n + bad == total and len(seen) <= count
                aud.append(
                    dict(
                        archive=k,
                        number=i,
                        context=cells[0],
                        term=cells[3],
                        chromosome=cells[-1].split(".")[-2],
                        status=status,
                        tests=total,
                        invalid=bad,
                        n_gene=len(seen),
                        bonf_gene=hits,
                    )
                )
    write(G / "lead_index.tsv", aud)
    print("leads", ch, sum(r["tests"] for r in aud), flush=True)
    write(G / "patchlist.tsv", (r for f in sorted((G / "patches").glob("*.tsv")) for r in rows(f)))


def combine():
    aud = []
    matched = []
    tot = collections.Counter()
    with gzip.open(G / "qtl.tsv.gz", "wt", compresslevel=2) as fo:
        cols = "archive number kind ensembl gene variant effect se nominal p_model adjusted rank".split()
        fo.write("\t".join(cols) + "\n")
        for x in small():
            k = x["archive"]
            i = x["number"]
            kind = x["kind"]
            src = out / (k + str(i) + ".gz")
            if not src.exists():
                aud.append(
                    dict(
                        archive=k,
                        number=i,
                        context=x["context"],
                        term=x["term"],
                        kind=kind,
                        status="missing",
                        records=0,
                        genes=0,
                        q05=0,
                        panel=0,
                        sha256="",
                    )
                )
                continue
            n = h = t = 0
            phen = set()
            with gzip.open(src, "rt") as f:
                q = next(f).strip().split("\t")
                a, b, c, d, e, g = [
                    q.index(a) if a else None
                    for a in (
                        ["variant_id", "b_gi", "b_gi_se", "pval_gi", "pval_emt", "pval_adj_bh"]
                        if kind == "top"
                        else [
                            "variant_id",
                            "slope",
                            "slope_se",
                            "pval_nominal",
                            "pval_beta",
                            "qval" if kind == "qval" else "rank",
                        ]
                    )
                ]
                for line in f:
                    s = line.rstrip("\n").split("\t")
                    gene = s[0]
                    phen.add(gene)
                    adj = s[g] if kind != "independent" else ""
                    rank = s[g] if kind == "independent" else ""
                    if adj and adj.lower() in ("nan", "na"):
                        adj = ""
                    assert not adj or 0 <= float(adj) <= 1, (src, adj)
                    r = [
                        k,
                        str(i),
                        kind,
                        gene,
                        sy.get(gene, ""),
                        s[a],
                        s[b],
                        s[c],
                        s[d],
                        s[e],
                        adj,
                        rank,
                    ]
                    fo.write("\t".join(r) + "\n")
                    n += 1
                    if adj and float(adj) < 0.05:
                        h += 1
                    if gene in panel:
                        t += 1
                        matched.append(dict(zip(cols, r)))
            tot[kind] += n
            aud.append(
                dict(
                    archive=k,
                    number=i,
                    context=x["context"],
                    term=x["term"],
                    kind=kind,
                    status="CRC_pass",
                    records=n,
                    genes=len(phen),
                    q05=h if kind != "independent" else "",
                    panel=t,
                    sha256=hashlib.sha256(gzip.decompress(src.read_bytes())).hexdigest(),
                )
            )
    write(G / "source_index.tsv", aud)
    write(G / "panel.tsv.gz", matched)
    print("official", tot, len(matched), sum(x["status"] == "missing" for x in aud))


if __name__ == "__main__":
    if "lead" in sys.argv:
        leads()
    if "summary" in sys.argv:
        combine()
