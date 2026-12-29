from classify import *


def gsm(f):
    m = re.search(r"GSM\d+", rows[f]["name"])
    return m[0] if m else ""


def raw(f):
    x = rows[f]
    return int(x["input_barcodes"]) > 100000 and primary(x) not in (
        "DDBJ GEA/E-GEAD-872",
        "GEO/GSE136831",
    )


def base(f):
    v = rows[f]
    return primary(v) + " " + re.sub("^(GSM|GSE)[0-9]+_|(?:raw|filtered)(?:_|\\.)", "", v["name"])


def redundant():
    exclude = {}
    seen = {}
    b = {base(f): f for f in rows if not raw(f)}
    for f in sorted(rows, key=lambda f: (rows[f]["project"].startswith("HCA"), raw(f), f)):
        v = rows[f]
        k = v["retained"], v["all_umi"], v["panel_umi"]
        if raw(f) and base(f) in b:
            exclude[f] = ("paired_filtered", b[base(f)])
            continue
        if k in seen:
            g = seen[k]
            a = rows[g]
            with (
                np.load(h7 / v["folder"] / v["path"]) as z1,
                np.load(h7 / a["folder"] / a["path"]) as z2,
            ):
                if all(
                    np.array_equal(z1[q], z2[q])
                    for q in ("total_umi", "features", "data", "indices", "indptr")
                ):
                    exclude[f] = ("identical_panel_and_depth", g)
                    continue
        seen[k] = f
    return exclude


if __name__ == "__main__":
    ex = redundant()
    save(
        "exclusions.tsv", [dict(file_id=f, reason=t, representative=g) for f, (t, g) in ex.items()]
    )
    print(Counter(t for t, g in ex.values()))
    print("raw only", Counter(primary(v) for f, v in rows.items() if raw(f) and f not in ex))
    print(
        "HCA",
        Counter(
            primary(v) for f, v in rows.items() if primary(v).startswith("HCA") and f not in ex
        ),
    )
