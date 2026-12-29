from bulk import *


def probe_set(id):
    if id == 121239:
        f = root / "HiMOHub_phase2/annotation/array_map.tsv.gz"
        m = pd.read_table(f, dtype=str, keep_default_na=False)
        return (
            m[m.platform.eq("GPL13158") & m.status.eq("unique") & m.symbol.isin(allg)]
            .set_index("probe_id")
            .symbol.to_dict()
        )
    f = root / "HiMOHub_phase3/bulk/sources/GPL10558.annot.gz"
    dic = {}
    for s in gzip.open(f, "rt", errors="replace"):
        if s.startswith("ILMN_"):
            k = s.split("\t")
            if len(k) >= 3 and k[2] in allg:
                dic[k[0]] = k[2]
    return dic


def patient_data(id):
    t = meta(id)
    sel = probe_set(id)
    rows = []
    with gzip.open(paths(id), "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                labels = next(csv.reader([line], delimiter="\t"))[1:]
            if line.startswith("!series_matrix_table_begin"):
                break
        names = next(csv.reader([next(f)], delimiter="\t"))[1:]
        for line in f:
            if line.startswith("!series_matrix_table_end"):
                break
            g, v = line.split("\t", 1)
            g = g.strip('"')
            if g in sel:
                rows.append(pd.Series(np.fromstring(v, dtype=float, sep="\t"), name=sel[g]))
    assert np.array_equal(t.index, names)
    y = pd.DataFrame(rows).groupby(level=0).mean().T.set_axis(names)
    print(id, "Genes", len(y.columns), "Missing", set(A + B) - set(y.columns))
    if id == 121239:
        t["pair"] = t["patient id"]
        t = t[t["disease state"].ne("Healthy")].copy()
        assert t.pair.nunique() == 65
    else:
        t["title"] = labels
        t = t[t.group == "SLE"].copy()
        t["pair"] = t.title.str.replace("V[0-9]+$", "", regex=True)
        assert t.title.str.contains("V[0-9]+$").all()
        assert not t.title.duplicated().any()
    t["sledai"] = t.sledai.astype(float)
    print(
        t.pair.nunique(),
        len(t),
        t.groupby("pair").size().value_counts().to_dict(),
        t.groupby("pair").sledai.nunique().value_counts().to_dict(),
    )
    z = score(y.loc[t.index])
    z["pair"] = pd.factorize(t.pair)[0]
    z["SLEDAI"] = t.sledai
    if id == 72326:
        z["flare"] = t.condition
    z.reset_index(drop=True).to_pickle(H / f"tmp_scores{id}.pkl")


if __name__ == "__main__":
    for id in [121239, 72326]:
        try:
            patient_data(id)
        except Exception:
            import traceback

            traceback.print_exc()
