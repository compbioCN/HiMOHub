from project import *

sys.path.insert(0, str(L))
import bulk as b, clinical as c

# clinical.py is imported from this directory when executed as a script via older release path first
import glob, gzip, csv


def arrays(num):
    t = b.meta(num)
    if num in [88884, 88885, 88886]:
        idx = {}
        for l in gzip.open(L / "GPL17586.table.gz", "rt", errors="ignore"):
            if not l.startswith("TC"):
                continue
            k = l.split("\t")
            if len(k) < 8:
                continue
            gs = {a.split(" // ")[1] for a in k[7].split(" /// ") if " // " in a} - {"---", ""}
            if len(gs) == 1 and gs & set(genes):
                idx[k[0]] = next(iter(gs))
        fn = glob.glob(str(Path(b.paths(num)).parent / "*preprocessed.txt.gz"))[0]
        records = []
        with gzip.open(fn, "rt") as f:
            col = f.readline().strip().replace('"', "").split("\t")[1:]
            assert len(set(col)) == len(t) and set(col) == set(t.cel)
            for s in f:
                x, v = s.split("\t", 1)
                g = x.strip('"').split(":")[0]
                if g in idx:
                    records.append(pd.Series(np.fromstring(v, dtype=float, sep="\t"), name=idx[g]))
        y = (
            pd.DataFrame(records)
            .groupby(level=0)
            .mean()
            .T.set_axis(col)
            .loc[t.cel]
            .set_axis(t.index)
        )
        if num == 88884:
            t = t[t.group == "SLE"]
        t = t.rename(columns={"subject_id": "person", "time": "visit"})
    else:
        c.allg = set(genes)
        idx = c.probe_set(num)
        records = []
        with gzip.open(b.paths(num), "rt", errors="replace") as f:
            for s in f:
                if s.startswith("!Sample_title"):
                    labels = next(csv.reader([s], delimiter="\t"))[1:]
                if s.startswith("!series_matrix_table_begin"):
                    break
            names = next(csv.reader([next(f)], delimiter="\t"))[1:]
            for s in f:
                if s.startswith("!series_matrix_table_end"):
                    break
                g, v = s.split("\t", 1)
                g = g.strip('"')
                if g in idx:
                    records.append(pd.Series(np.fromstring(v, dtype=float, sep="\t"), name=idx[g]))
        assert np.array_equal(t.index, names)
        y = pd.DataFrame(records).groupby(level=0).mean().T.set_axis(t.index)
        if num == 121239:
            t = t[t["disease state"] != "Healthy"].copy()
            t["person"] = t["patient id"]
        else:
            t["title"] = labels
            t = t[t.group == "SLE"].copy()
            t["person"] = t.title.str.replace("V[0-9]+$", "", regex=True)
        t["sledai"] = pd.to_numeric(t.sledai)
    y = y.loc[t.index]
    assert y.notna().all().all()
    print(num, t.columns.tolist(), y.shape, set(genes) - set(y), flush=True)
    keep = [
        "visit",
        "treatment",
        "race",
        "sex",
        "batch",
        "age_at_baseline",
        "sledai_at_baseline",
        "antidsdna_at_baseline",
        "c3_at_baseline",
        "c4_at_baseline",
        "condition",
        "sledai",
        "adna_at_baseline",
        "c3base",
        "c4base",
    ]
    t["person"] = pd.factorize(t.person)[0]
    t = t[["person"] + [k for k in keep if k in t]]
    t.reset_index(drop=True).join(y.reset_index(drop=True)).to_pickle(H / f"array{num}.pkl")


if __name__ == "__main__":
    for num in [121239, 72326, 88884, 88885, 88886]:
        arrays(num)
