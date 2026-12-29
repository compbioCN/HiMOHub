from base import *
from collections import Counter

G = Path("genetics")
studies = {r["project"]: r for r in rows(T / "studies.tsv")}
windows = {
    g: (c, a, b) for c, a, b, g in (x.split() for x in (G / "windows.txt").read_text().splitlines())
}
data = [x for x in rows(T / "manifest.tsv") if x["source"] == "GWAS Catalog"]


def gsummary(strict):
    a = []
    z = []
    for r in data:
        v = studies[r["projects"]]
        n = v["accession"]
        f = G / "scans" / (n + ".txt")
        base = dict(project=n, disease_id=v["disease_ids"], trait=v["title"], file_id=r["file_id"])
        u = []
        if f.exists():
            vals = f.read_text().splitlines()
            s, k, b, m = vals[0].split("\t")
            for x in vals[1:]:
                g, count, h, p, pos, rs = x.split("\t")
                c, l, hg = windows[g]
                assert (
                    0 <= int(h) <= int(count)
                    and int(l) <= int(pos) <= int(hg)
                    and 0 <= float(p) <= 1
                    and (int(h) > 0) == (float(p) < 5e-8)
                )
                u.append(
                    dict(
                        project=n,
                        gene=g,
                        chrom=c,
                        position=pos,
                        variant=rs,
                        p_min=p,
                        n_variant_rows=count,
                        rows_below_5e8=h,
                    )
                )
            assert len({x["gene"] for x in u}) == len(u)
            z.extend(u)
            a.append(
                dict(
                    **base,
                    scan="ok",
                    rows=s,
                    coordinates=k,
                    invalid_p_window=b,
                    format=m,
                    windows=len(u),
                    positive_windows=sum(float(x["p_min"]) < 5e-8 for x in u),
                )
            )
        else:
            a.append(
                dict(
                    **base,
                    scan="pending",
                    rows="",
                    coordinates="",
                    invalid_p_window="",
                    format="",
                    windows="",
                    positive_windows="",
                )
            )
    print(
        "scanned",
        sum(x["scan"] == "ok" for x in a),
        "of",
        len(a),
        "windows with data",
        len(z),
        "records passed threshold",
        sum(float(x["p_min"]) < 5e-8 for x in z),
        "GB",
        round(sum(int(x["expected_bytes"]) for x, r in zip(data, a) if r["scan"] == "ok") / 1e9, 1),
    )
    if strict:
        assert all(x["scan"] == "ok" for x in a)
    write(G / "gwas.tsv.gz", z)
    write(G / "trait.tsv", a)


if __name__ == "__main__":
    gsummary("--strict" in sys.argv)
