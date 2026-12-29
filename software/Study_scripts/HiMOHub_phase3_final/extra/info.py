from loc import *

keys = {
    pr["accession"].split("-")[-1]
    if pr["source"] == "ArrayExpress"
    else pr["accession"][:8]
    if pr["source"] == "HCA"
    else pr["accession"]: k
    for k, pr in Pr.items()
}


def data(i, category="result"):
    return sorted(
        [r for r in Y[keys[str(i)]] if r["category"] == category], key=lambda r: r["name"]
    )


def obs(i):
    return list(C.execute("select * from observations where project=?", (keys[str(i)],)))


def show(k):
    i = keys[k]
    r = Pr[i]
    v = data(k)
    w = obs(k)
    print(
        k,
        r["title"][:76],
        r["disease_ids"],
        round(sum(int(x["expected_bytes"]) for x in v) / 1e6),
        len(v),
    )
    print(v[0]["name"], v[0]["format"], v[0]["disposition"], v[0]["mtx_match"], v[-1]["name"])
    print(
        [
            (
                a["sample_id"][:22],
                (a["subject_key"] or "")[:12],
                (a["group_label"] or "")[:14],
                (a["tissue"] or "")[:10],
            )
            for a in w[:2]
        ]
    )
    print([(a["name"], int(a["expected_bytes"])) for a in data(k, "annotation")[:3]])


if __name__ == "__main__":
    if len(sys.argv) == 1:
        print(list(keys))
    else:
        for k in sys.argv[1:]:
            show(k)
