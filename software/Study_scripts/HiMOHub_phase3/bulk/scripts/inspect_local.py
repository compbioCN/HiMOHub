from common import *
from concurrent.futures import ThreadPoolExecutor
import sys

groups = {g: (files(g), samples(g)) for g in sys.argv[1:]}


def probe(g):
    fs, ss = groups[g]
    out = []

    def show(*data):
        out.append(" ".join(map(str, data)))

    show(g, len(ss))
    for z in set(r["group_label"] for r in ss):
        s = [r for r in ss if r["group_label"] == z]
        for r in [s[0], s[-1]]:
            show(z, len(s), r["title"], r["source_name"], r["characteristics_json"])
    for f in fs[:6]:
        p = f["review_path"]
        if p and p[0] != "/":
            p = p1 / p
        name = f["name"]
        if not p or not name.endswith((".txt.gz", ".csv.gz", ".tsv.gz", ".txt", ".tsv", ".csv")):
            show(name)
            continue
        with (gzip.open if name.endswith(".gz") else open)(p, "rt", errors="ignore") as src:
            if "series_matrix" in name:
                for l in src:
                    if l.startswith(
                        (
                            "!Sample_data_processing",
                            "!Series_summary",
                            "!Series_pubmed_id",
                            "!Series_overall_design",
                        )
                    ):
                        show(l.strip().split("\t")[0], l.strip().split("\t")[1][:350])
                    if l.startswith("!series_matrix_table_begin"):
                        break
            show(name, next(src, "").strip()[:160], next(src, "").strip()[:105])
    return "\n".join(out)


with ThreadPoolExecutor(6) as ex:
    for text in ex.map(probe, groups):
        print(text, flush=True)
