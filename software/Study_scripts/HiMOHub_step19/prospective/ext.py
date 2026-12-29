from prep import *


def extract():
    anno = pd.read_table(R / "HiMOHub_phase3_final/bulk/array_map.tsv.gz", dtype=str)
    plan = read(S14 / "plan.tsv").set_index("model")
    source = pd.read_pickle(Q / "metadata.pkl")
    coverage = []
    cache = {}
    required = np.unique(sum([genes[x] for x in panels], []))
    for label, m, week in [
        ("GSE117239", "A1049", 12),
        ("GSE178228", "B124", 4),
        ("GSE201827", "A1073", 12),
    ]:
        a = source[
            source.project.eq("GEO/" + label)
            & source.tissue_raw.isin(["Lesional", "skin", "LS", "L"])
        ].copy()
        print(label, a.tissue_raw.value_counts())
        a["visit"] = (
            a.time_raw.str.extract(r"(?i)(?:week |W)([0-9]+)", expand=False).fillna(0).astype(int)
        )
        assert (
            not a.duplicated(["donor_id", "visit"]).any()
            and a.groupby("donor_id").treatment_raw.nunique().max() == 1
        )
        a["pasi"] = pd.to_numeric(
            a.characteristics_json.str.extract(r'pasi: ([^"]+)', expand=False), errors="coerce"
        )
        a["response"] = a.characteristics_json.str.extract(r'week 12: ([^"]+)', expand=False).map(
            {"R": 1, "NR": 0}
        )
        ref = a[a.visit == 0].set_index("donor_id")
        mp = (
            anno[(anno.platform == plan.loc[m, "src"]) & anno.symbol.isin(required)]
            .set_index("feature")
            .symbol
        )
        assert mp.index.is_unique
        with gzip.open(plan.loc[m, "fn"], "rt") as s:
            for line in s:
                if line.startswith("!series_matrix_table_begin"):
                    break
            x = pd.read_table(s, index_col=0, comment="!", low_memory=False)
        x.index = x.index.astype(str)
        t = x.loc[x.index.isin(mp.index)]
        y = t.groupby(mp.reindex(t.index)).median().T
        assert y.index.is_unique and y.columns.is_unique
        print(label, len(y), len(ref), np.nanquantile(y, [0, 0.1, 0.9, 1]))
        b = y.loc[ref.sample_id]
        norm = (y - b.mean()) / b.std(ddof=1)
        score = pd.DataFrame()
        for outcome in panels:
            available = sorted(set(genes[outcome]) & set(norm))
            if outcome == "Four":
                assert len(available) == 4
            coverage.append(
                dict(cohort=label, key=outcome, count=len(available), genes="|".join(available))
            )
            score[outcome] = norm[available].mean(1)
        s0 = score.loc[ref.sample_id]
        score = (score - s0.mean()) / s0.std(ddof=1)
        assert np.isfinite(score).all().all()
        d = ref[["treatment_raw", "pasi", "response"]].rename(
            columns={"pasi": "PASI0", "response": "source75"}
        )
        d["arm"] = d.treatment_raw.isin(["Etanercept", "Secukinumab"]).astype(int)
        d["dose"] = d.treatment_raw.eq("Ustekinumab 90 mg").astype(int)
        for w in [0, 1, week] + ([52] if label == "GSE201827" else []):
            t = a[a.visit == w].set_index("donor_id")
            if w == week:
                d["PASI"] = t.pasi
            if w == 1 and not len(t):
                continue
            f = score.loc[t.sample_id].set_axis(t.index)
            d = d.join(f.add_suffix({0: "0", 1: "1", week: "", 52: "52"}[w]))
        if label != "GSE201827":
            d["d1"] = d.Four1 - d.Four0
            d["PASI75"] = pd.Series((d.PASI <= d.PASI0 * 0.25).astype(int), index=d.index).where(
                d.PASI.notna()
            )
        print(label, d.notna().sum().to_dict())
        cache[label] = d
    export(coverage, "trial_genes")
    pd.to_pickle(cache, Q / "external.pkl")


if __name__ == "__main__":
    extract()
