from screen import *

d = files().query('category=="result" and not excluded')
d = (
    d[d.ext.isin("txt tsv tabular processed_matrix results sf csv tab".split())]
    .sort_values("expected_bytes", ascending=False)
    .drop_duplicates(["idx", "ext"])
    .sort_values("idx")
)
with ThreadPoolExecutor(12) as p:
    for t, l in zip(d.itertuples(), p.map(inspect, d.itertuples())):
        print(t.idx, t.ext, l.replace("\n", " ").replace("\r", " ")[:200], flush=True)
