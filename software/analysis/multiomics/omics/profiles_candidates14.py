from profiles_base14 import *
import csv, gzip, os, re

gf = read(d / "geo_files.tsv")
groups = (
    gf.groupby("project")
    .sample_rows.apply(lambda x: sum(int(t) for t in x if t.isdigit()))
    .to_dict()
)
g = f[
    (f.category == "result")
    & (~f.name.str.contains("series_matrix|raw_counts_GRCh38.*NCBI.tsv.gz", case=False))
    & ~f.name.str.match("GSM")
].copy()
g = g[
    ~g.project.isin(
        f[
            (f.category == "result")
            & f.name.str.contains("series_matrix|raw_counts_GRCh38.*NCBI.tsv.gz", case=False)
        ].project
    )
]
g = g[
    (
        g.name.str.contains(
            r"\.(?:tsv|csv|txt|tab|tabular|g026|processed_matrix|gct)(?:.gz)?$", case=False
        )
        & ~g.name.str.contains(
            r"dif[f]?[-_ ]?(?:ex|gene)|fold[-_ ]?change|\bDEG|methyl|comparison|^RG_|_DE_|statistical|cluster|\.bcMatrix|cellbarcode|_barcodes|_markers|deconvol|_metadata|\.ann\.",
            case=False,
        )
        & g.expected_bytes.between(250, 120000000)
    )
].copy()
g = g[g.groupby("project").project.transform("size") <= 10]


def preview(r):
    try:
        with (gzip.open if r.path.endswith(".gz") else open)(r.path, "rt", errors="replace") as h:
            ls = []
            for s in h:
                if not s.strip() or s.startswith("#"):
                    continue
                ls.append(s)
                if len(ls) == 4:
                    break
        sep = "\t" if ls[0].count("\t") >= ls[0].count(",") else ","
        rows = list(csv.reader(ls, delimiter=sep))
        hdr = rows[0]
        v = rows[1]
        if len(hdr) + 1 == len(v):
            hdr = [""] + hdr
        return len(hdr), groups.get(r.project, 0), len(v), [s[:22] for s in hdr[:3]], v[0][:23]
    except:
        return 0, 0, 0, [], ""


if __name__ == "__main__":
    print(g.shape, g.project.nunique(), g.expected_bytes.sum())
    from concurrent.futures import ThreadPoolExecutor

    rows = g.sort_values("expected_bytes", ascending=False).drop_duplicates("project")
    with ThreadPoolExecutor(12) as p:
        for t, r in zip(p.map(preview, rows.itertuples()), rows.itertuples()):
            print(r.idx, r.project.split("/")[-1], *t[:3])
