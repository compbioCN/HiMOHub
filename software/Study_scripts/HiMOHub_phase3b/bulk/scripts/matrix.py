from common import *
from sel import *
import re, openpyxl, shutil

work = Path(os.getenv("HIMO_WORK", "work"))
skip = {
    39340: "negative values on broad intensity scale",
    34248: "negative Rosetta intensities",
    41662: "negative Rosetta intensities",
    36830: "GeneSpring relative scale not established",
    224758: "unresolved library labels",
}
log = []
for g in fn:
    p = work / f"{g}.src"
    dst = work / f"{g}.gz"
    if g in skip:
        log.append(
            dict(
                accession="GSE" + str(g),
                status=skip[g],
                columns="",
                dropped_ids="",
                metadata_sha256="",
            )
        )
        continue
    desc = ""
    drop = 0
    names = {}
    if g in (243173, 351251, 311923):
        (r,) = [f for f in files(g) if "series_matrix" in f["name"]]
        meta = Path(r["review_path"])
        meta = meta if meta.is_absolute() else p1 / meta
        desc = digest(meta)
        with gzip.open(meta, "rt") as f:
            for row in csv.reader(f, delimiter="\t"):
                if not row:
                    continue
                if row[0] == "!Sample_geo_accession":
                    ids = row[1:]
                if row[0] == "!Sample_description" and not names:
                    names = dict(
                        zip(ids, (s.removeprefix("Library name: ") for s in row[1:]), strict=True)
                    )
        assert len(names) == len(samples(g))
        write(work / f"{g}.key", [dict(sample_id=k, label=v) for k, v in names.items()])
    if g in arrays:
        with gzip.open(p, "rt") as f:
            for l in f:
                if l.startswith("!series_matrix_table_begin"):
                    break
            h = next(csv.reader(f, delimiter="\t"))
        shutil.copyfile(p, dst)
    else:
        if g == 351251:
            with p.open("rb") as f:
                b = openpyxl.load_workbook(f, read_only=True)
                tab = list(b.active.values)
                b.close()
            assert tab[0][0:3] == ("ENSEMBL", "ENTREZID", "SYMBOL")
            tab = [[r[0]] + list(r[3:]) for r in tab]
            assert all(
                type(i) in (int, float) and int(i) == i and i >= 0
                for row in tab[1:]
                for i in row[1:]
            )
        else:
            with gzip.open(p, "rt") as f:
                tab = list(csv.reader(f, delimiter="," if fn[g].endswith(".csv.gz") else "\t"))
        head = tab.pop(0)
        if g == 199152:
            ix = [1] + [j for j, k in enumerate(head) if k.endswith("_GeneCount")]
        elif g == 311923:
            ix = list(range(7))
        else:
            ix = list(range(len(head)))
        h = [head[j] for j in ix]
        h[0] = "feature"
        assert len(h) == len(samples(g)) + 1, (g, len(h))
        totals = collections.Counter(x[ix[0]] for x in tab)
        with gzip.open(dst, "wt") as f:
            wr = csv.writer(f, delimiter="\t", lineterminator="\n")
            wr.writerow(h)
            for row in tab:
                assert len(row) == len(head)
                a = row[ix[0]]
                if (
                    not a
                    or totals[a] > 1
                    or a in ("NA", "NaN", "null", "---")
                    or re.fullmatch("[0-9]+-[A-Za-z]{3}", str(a))
                ):
                    drop += 1
                    continue
                wr.writerow([row[j] for j in ix])
        del tab
    assert len(set(h)) == len(h)
    (work / f"{g}.cols").write_text("\n".join(h) + "\n")
    log.append(
        dict(
            accession="GSE" + str(g),
            status="processed",
            columns=len(h) - 1,
            dropped_ids=drop,
            metadata_sha256=desc,
        )
    )
    print(g, len(h) - 1, drop, flush=True)
write("matrix_review.tsv", log)
