"""Independent checks, extra sensitivity tables and prediction errors."""

from base import *
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline


def heldout():
    p = load(out / "predictions.tsv.gz")
    assert p.groupby(["cohort", "row", "endpoint", "split", "rep"]).fold.nunique().eq(1).all()
    assert p.groupby(["cohort", "row", "endpoint", "split", "rep", "features"]).size().eq(1).all()
    c = get("center")
    v = get("ibdome")
    x = c.merge(v[["row", "recorded_meds", "tissue_score"]], on="row", validate="1:1")
    x["records"] = np.where(
        x.recorded_meds.isna(), "No linked medication record", "Medication recorded"
    )
    # Severity and tissue score are diagnostic error strata only, never blood model features.
    x["severity"] = x.groupby("dx").pathology.transform(
        lambda z: np.where(z >= z.quantile(0.75), "Upper quarter or ties", "Below upper quarter")
    )
    x["activity"] = x.groupby("dx").tissue_score.transform(
        lambda z: np.where(z >= z.quantile(0.75), "Upper quarter or ties", "Below upper quarter")
    )
    rows = []
    for field in ["region", "sampling_procedure", "records", "severity", "activity", "center"]:
        for (dx, g), sub in x.groupby(["dx", field]):
            for f in [
                "Serum panel",
                "Serum trio",
                "Tissue RNA",
                "Matched RNA",
                "CXCL9",
                "Covariates",
                "Serum + tissue",
            ]:
                d = sub[f] - sub.pathology
                rows.append([dx, f, field, g, len(sub), d.abs().mean(), d.mean(), (d < 0).mean()])
    save(
        pd.DataFrame(
            rows,
            columns=[
                "dx",
                "features",
                "field",
                "stratum",
                "n",
                "mae",
                "pred_minus_observed",
                "underestimate_fraction",
            ],
        ),
        "strata",
    )
    for c0, g in p[p.split.eq("center")].groupby("cohort"):
        assert g.merge(v[["row", "center"]], on="row").groupby("center").fold.nunique().eq(1).all()
    q = (
        p.groupby(["cohort", "endpoint", "features", "split", "row"])
        .agg(obs=("obs", "first"), pred=("pred", "mean"))
        .reset_index()
    )
    result = []
    for k, sub in q.groupby(["cohort", "endpoint", "features", "split"]):
        bins = pd.qcut(sub.pred, 4, duplicates="drop", labels=False)
        for i, g in sub.groupby(bins):
            result.append([*k, int(i) + 1, len(g), g.pred.mean(), g.obs.mean(), g.obs.std()])
    save(
        pd.DataFrame(
            result,
            columns=[
                "cohort",
                "endpoint",
                "features",
                "split",
                "bin",
                "n",
                "mean_predicted",
                "mean_observed",
                "sd_observed",
            ],
        ),
        "calibration",
    )


def scoring():
    cp = load(rootdir / "bulk_contrasts/scripts/programs.tsv")
    rows = [
        [r.program, r.symbols, "bulk comparison"]
        for r in cp.itertuples()
        if r.program in ["IFN", "Cytotoxic"]
    ]
    rows.append(
        ["Epi29", " ".join(get("ibdome_panel").gene), "cohort inventory MP_Epithelial_01 excluding CXCL11"]
    )
    rows.append(["CXCL", "CXCL9 CXCL10 CXCL11", "Matched RNA and protein"])
    skin = load(rootdir / "program_transfer/skin/programs.tsv")
    for r in skin.itertuples():
        if r.program in ["SK1", "SK2", "SK3", "SK4"]:
            rows.append([r.program, r.panel.replace(",", " "), "program transfer skin NMF"])
    save(pd.DataFrame(rows, columns=["program", "genes", "origin"]), "signatures")
    supp = load(rootdir / "cohort_inventory/therapy/coverage.tsv")
    save(
        supp[
            supp.model.isin(["D201827", "D268958", "XA823"])
            & supp.program.isin(["SK1", "SK2", "SK3", "SK4"])
        ],
        "skin_coverage",
    )


def batches():
    d = load(out / "CITE_counts.tsv.gz")
    ch = d.columns[d.columns.get_loc("CD45RA") :]
    assert len(ch) == 42 and len(d) == 60213 and d.library.nunique() == 16
    feat = [k for k in ch if k != "mIgG1"]
    clr = np.log1p(d[ch].values)
    clr -= clr.mean(1, keepdims=True)
    x = pd.DataFrame(clr, columns=ch)[feat].values
    hold = []
    for label, pos, neg in [
        ("CD8 vs CD4", ["T.05", "T.07", "T.10"], ["T.01", "T.04", "T.09", "T.16"]),
        ("T.04 vs T.03", ["T.04"], ["T.03"]),
        ("T.07 vs T.05", ["T.07"], ["T.05"]),
        ("T.09 vs T.04", ["T.09"], ["T.04"]),
    ]:
        use = d.cluster.isin(pos + neg)
        y = d.cluster.isin(pos).to_numpy(int)
        for k in d.batch.unique():
            train, valid = use & d.batch.ne(k), use & d.batch.eq(k)
            if min(np.bincount(y[valid], minlength=2)) < 10:
                continue
            model = make_pipeline(
                StandardScaler(),
                LogisticRegression(alpha=10, max_iter=200, class_weight="balanced"),
            )
            model.fit(x[train], y[train])
            auc = roc_auc_score(y[valid], model.predict_proba(x[valid])[:, 1])
            hold.append([label, k, valid.sum(), int(y[valid].sum()), auc])
    save(pd.DataFrame(hold, columns=["contrast", "batch", "n", "n1", "auroc"]), "cite_batch")
    print(get("cite_batch"))


if __name__ == "__main__":
    scoring()
    heldout()
    batches()
