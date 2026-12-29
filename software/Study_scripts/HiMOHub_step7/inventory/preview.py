from common import *
import concurrent.futures

cand = defaultdict(list)
for i in ids:
    p = manifest[i]["projects"]
    if (
        p in projects
        and projects[p]["status"] != "modeled"
        and manifest[i]["category"] == "result"
        and "text" in probes[i]["detected"]
        and i not in mtx
    ):
        cand[p].append(i)
fids = sorted(
    {
        f
        for p, v in cand.items()
        for f in v
        if ti(manifest[f]["expected_bytes"]) >= 1000000 or len(v) <= 12
    }.union({sorted(v)[0] for v in cand.values()})
)


def preview(f):
    p = Path(manifest[f]["path"])
    z = dict(
        file_id=f,
        project=manifest[f]["projects"],
        name=p.name,
        n_rows=0,
        width_first=0,
        width_body=0,
        numeric_rate="",
        integer_rate="",
        classification="review",
        issue="",
    )
    try:
        with (gzip.open if "gzip" in probes[f]["detected"] else open)(p, "rb") as h:
            a = []
            for _ in range(5):
                line = h.readline(4 * 1024 * 1024)
                if len(line) == 4 * 1024 * 1024:
                    raise ValueError("row too long")
                if line:
                    a.append(line.decode("utf-8-sig", errors="replace").strip("\n\r"))
        assert len(a) >= 3
        sep = "\t" if a[1].count("\t") >= a[1].count(",") else ","
        lines = list(csv.reader(a, delimiter=sep))
        width = len(lines[1])
        vals = []
        for row in lines[1:]:
            for x in row[1:129]:
                try:
                    vals.append(float(x))
                except ValueError:
                    pass
        n = sum(len(row[1:129]) for row in lines[1:])
        rate = len(vals) / max(1, n)
        intlike = sum(y.is_integer() and y >= 0 for y in vals) / max(1, len(vals))
        z.update(
            n_rows=len(lines),
            width_first=len(lines[0]),
            width_body=width,
            numeric_rate=round(rate, 4),
            integer_rate=round(intlike, 4),
        )
        z["classification"] = (
            "wide_numeric_preview"
            if width >= 20 and all(len(row) == width for row in lines[1:]) and rate >= 0.95
            else "narrow_numeric_preview"
            if rate >= 0.95
            else "other_preview"
        )
    except Exception as err:
        z["issue"] = str(err)[:75] or type(err).__name__
    return z


with concurrent.futures.ThreadPoolExecutor(8) as pool:
    out = list(pool.map(preview, fids))
save("table_preview.tsv", out)
print(len(fids), Counter(x["classification"] for x in out))
