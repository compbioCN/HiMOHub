from staging import *

if __name__ == "__main__":
    for fmt in ("mtx", "h5", "mtx_tar", "h5_zip"):
        pool = [r for r in rows.values() if r["format"] == fmt]
        print(
            fmt,
            len(pool),
            sum(int(mf[r["file_id"]]["expected_bytes"]) for r in pool),
            Counter(r["origin"] for r in pool),
        )
        if fmt == "mtx":
            print(
                sum(int(mtx[r["file_id"]]["entries"]) for r in pool),
                max(int(mtx[r["file_id"]]["entries"]) for r in pool),
            )
        for x in sorted(pool, key=lambda x: -int(mf[x["file_id"]]["expected_bytes"]))[:4]:
            print(x["name"][:80], x["input_barcodes"], x["retained"])
    a = defaultdict(list)
    for x in rows.values():
        a[x["project"]].append(x)
    save(
        "input.tsv",
        [
            dict(
                project=k,
                n=len(v),
                formats=",".join(set(r["format"] for r in v)),
                N=sum(int(r["input_barcodes"]) for r in v),
                ncell=sum(int(r["retained"]) for r in v),
                examples=";".join(x["name"] for x in v[:2]),
            )
            for k, v in a.items()
        ],
    )
