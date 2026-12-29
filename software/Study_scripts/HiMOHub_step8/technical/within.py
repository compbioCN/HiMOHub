from technical_overlap import *


def check(t):
    i, j = t.ua, t.ub
    h = groups[i].merge(groups[j], on="barcode", validate="1:1", suffixes=("_a", "_b"))
    v = h.sample(min(90, len(h)), random_state=37)
    _, x, ok = project((i, v.row_a.values))
    _, y, b = project((j, v.row_b.values))
    ok &= b
    x = x[:, ok].astype("f")
    y = y[:, ok].astype("f")
    x.data = np.log1p(x.data)
    y.data = np.log1p(y.data)
    c = cos(x, y)
    sh = cos(x, y[np.roll(np.arange(len(v)), 1)])
    desc = dict(
        source=i,
        partner=j,
        pa=t.pa,
        pb=t.pb,
        shared=len(h),
        matched=np.median(c),
        shuffled=np.median(sh),
        p10=np.quantile(c, 0.1),
    )
    return desc, h if np.median(c) > 0.83 and np.median(c) > np.median(sh) + 0.15 else None


if __name__ == "__main__":
    a = pd.read_pickle(".tmp/tech_barcoded.pkl")
    p = pd.read_csv("technical_pairs.tsv", sep="\t", dtype=str)
    t = set(p.ua) | set(p.ub)
    a = a[a.unit.isin(t) & a.barcode.ne("")].drop_duplicates(["unit", "barcode"], keep=False)
    groups = {k: d for k, d in a.groupby("unit")}
    tasks = list(p.itertuples(index=False, name="P"))
    from types import SimpleNamespace

    with ProcessPoolExecutor(5, mp_context=multiprocessing.get_context("fork")) as pool:
        checks = list(pool.map(check, [SimpleNamespace(**d) for d in p.to_dict("records")]))
    reports = pd.DataFrame([r for r, h in checks])
    reports.to_csv("within_candidate_checks.tsv", sep="\t", index=False)
    r = []
    for s, h in checks:
        if h is None:
            continue
        print(s, flush=True)
        h = h.rename(
            columns={
                "unit_b": "unit",
                "row_b": "row",
                "unit_a": "retained_unit",
                "row_a": "retained_row",
            }
        )
        h["reason"] = (
            "same sample SC identifier, matched barcode and concordant expression"
            if s["pa"] == "GEO/GSE244781"
            else "paired library barcode and concordant expression"
        )
        r.append(h[["unit", "row", "retained_unit", "retained_row", "reason"]])
    d = pd.concat(r, ignore_index=True)
    assert (
        not d.duplicated(["unit", "row"]).any()
        and not d.duplicated(["retained_unit", "retained_row"]).any()
    )
    d.to_csv(
        "within_rows.tsv.gz",
        sep="\t",
        index=False,
        compression={"method": "gzip", "compresslevel": 1},
    )
    print("rows", len(d), flush=True)
