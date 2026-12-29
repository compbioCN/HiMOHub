from results import *
import hashlib
from openpyxl.utils import get_column_letter


def verify_platform():
    old = read("selected_probes.tsv")
    data = []
    with gzip.open("GPL17586.table.gz", "rt", errors="ignore") as inf:
        for line in inf:
            if line.startswith("!platform_table_end"):
                break
            if not line.startswith("TC"):
                continue
            k = line.split("\t")
            gs = {a.split(" // ")[1] for a in k[7].split(" /// ") if " // " in a} - {"---", ""}
            if len(gs) == 1 and gs & allg:
                data.append({"probe": k[0], "gene": next(iter(gs))})
    assert line.startswith("!platform_table_end")
    assert pd.DataFrame(data).equals(old)
    print(
        "Complete platform checked",
        len(old),
        "records",
        hashlib.sha256(Path("GPL17586.table.gz").read_bytes()).hexdigest(),
    )


def confirm():
    d = pd.read_pickle("tmp_data.pkl")
    with np.load("tmp_pseudobulk.npz") as a:
        y = a["y"]
        genes = a["gene"]
    assert len(d) == len(y)
    t = d.state.ne("na").values.astype(int)
    assert np.allclose(d.STAT1, activity(genes, y, t))
    lib = y.sum(axis=1)
    target = (np.isin(genes, list(targets))) & (
        ((y >= 2) & (y * 1e6 >= lib[:, None])).sum(0)
        >= max(3, int(0.5 * min(t.sum(), (1 - t).sum())))
    )
    z = np.log2(1 + y[:, target] * 1e6 / lib[:, None])
    z -= z.mean(0)
    z /= z.std(0, ddof=1)
    d["signedMean"] = (z @ np.asarray([M[g] for g in genes[target]])) / target.sum()
    r = []
    for k in ["signedMean", "STAT1"]:
        z = d.pivot(index="pair", columns="state", values=k)[["flare", "treated"]].dropna()
        a = z.treated - z.flare
        res = st.ttest_1samp(a, 0)
        c = d.loc[d.state.eq("managed")]
        cor = st.pearsonr(c.balance, c[k])
        r.append(
            dict(
                method=k,
                targets=target.sum(),
                n=len(z),
                delta=a.mean(),
                lo=res.confidence_interval().low,
                hi=res.confidence_interval().high,
                p_pair=res.pvalue,
                r_managed=cor.statistic,
                p_managed=cor.pvalue,
            )
        )
    print(save(r, "scoring"))


def workbook():
    m = {}
    for name in [
        "balance",
        "balance_source",
        "matched_denominators",
        "projection_summary",
        "projection_source",
    ]:
        d = read(S15 / "differential" / (name + ".tsv"))
        if name == "balance":
            d = d[d.scope == "at_least_5"]
        if name == "balance_source":
            d = d[(d.minimum >= 5) & (d.pair == "T.09/T.13")].copy()
            pick = d.cid.tolist()
        if name == "matched_denominators":
            d = d[d.cid.isin(pick) & d.cluster.isin(["T.09", "T.13"])]
        m[name] = d
    m["Pediatric"] = read(S15 / "output/S23/group.tsv").query("id==54")
    for k in [
        "states",
        "managed",
        "pairs",
        "scoring",
        "baseline",
        "adjusted",
        "components",
        "joint",
        "serology",
        "activity",
        "trial",
        "dosing",
        "selected_probes",
    ]:
        m[k] = read(k + ".tsv")
    with pd.ExcelWriter("F3_tables.xlsx", engine="openpyxl") as f:
        for name, d in m.items():
            assert np.isfinite(d.select_dtypes("number").values).all(), name
            d.to_excel(f, index=False, sheet_name=name)
            w = f.sheets[name]
            w.freeze_panes = "B2"
            w.auto_filter.ref = w.dimensions
            for i, col in enumerate(d.columns):
                w.column_dimensions[get_column_letter(i + 1)].width = max(
                    13, min(40, max(d[col].astype(str).map(len).max(), len(col)) + 2)
                )


if __name__ == "__main__":
    verify_platform()
    confirm()
    workbook()
