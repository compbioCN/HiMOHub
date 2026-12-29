"""Explore all IBDome Olink targets against the tissue program and pathology scores."""

from ibdome_pilot import paired, source, closing, sqlite3, here, np, pd, rankdata
from scipy.stats import t, false_discovery_control


def associations(z):
    n = len(z)
    design = pd.get_dummies(
        z[["region", "batch", "sampling_procedure", "sex", "dataset"]], drop_first=True, dtype=float
    )
    X = np.column_stack((np.ones(n), rankdata(z.age), design))
    Y = rankdata(z[["NPX", "tissue_score", "pathology"]].to_numpy(), axis=0)
    coef, _, k, _ = np.linalg.lstsq(X, Y, rcond=None)
    R = Y - X @ coef
    rho = np.corrcoef(R.T)[0, 1:]
    dof = n - k - 1
    assert dof > 0 and np.isfinite(rho).all()
    p = 2 * t.sf(np.abs(rho) * np.sqrt(dof / (1 - rho * rho)), dof)
    return list(zip(rho, p))


def run(db):
    data = paired(db)
    ser = pd.read_sql_query(
        "select sample_id as serum_id,Assay as assay,UniProt as accession, OlinkID as oid,NPX from data_olink",
        db,
    )
    assert not ser.duplicated(["serum_id", "oid"]).any()
    assert ser.oid.nunique() == 92
    all_people = data.merge(ser[["oid", "assay", "accession"]].drop_duplicates(), how="cross")
    full = all_people.merge(
        ser, on=["serum_id", "oid", "assay", "accession"], how="left", validate="1:1"
    )
    rows = []
    for (oid, label, up), g in full.groupby(["oid", "assay", "accession"]):
        results = [
            dict(assay=label, UniProt=up, OlinkID=oid, endpoint=k)
            for k in ["tissue_29", "pathology"]
        ]
        for dx, d in g.groupby("dx"):
            assert d.subject_id.nunique() == len(d) == dict(CD=118, UC=68)[dx]
            z = d[np.isfinite(d.NPX)]
            valid = len(z) >= len(d) * 0.60 and z.NPX.nunique() >= 5
            for row, (rho, p) in zip(results, associations(z) if valid else [(None, None)] * 2):
                row["n_" + dx] = len(z)
                row["rho_" + dx] = rho
                row["p_" + dx] = p
        for row in results:
            a, b = row["rho_CD"], row["rho_UC"]
            if a is not None and b is not None:
                row["p_both"] = max(row["p_CD"], row["p_UC"]) if a * b > 0 else 1.0
            rows.append(row)
    d = pd.DataFrame(rows)
    assert len(d) == 184
    # Missing endpoints receive p=1 in the correction and stay blank in the report.
    for k in ["CD", "UC", "both"]:
        col = d["p_" + k]
        d["q_" + k] = np.where(col.isna(), np.nan, false_discovery_control(col.fillna(1.0)))
    print(d.groupby("endpoint").agg({"p_both": "count", "p_CD": "count", "p_UC": "count"}))
    print((d[["q_CD", "q_UC", "q_both"]] < 0.05).groupby(d.endpoint).sum())
    d = d.sort_values(["q_both", "p_both", "assay", "endpoint"])
    print(d.head(6).round(4).to_string(index=False))
    d.to_csv(here / "ibdome_serum.tsv", sep="\t", index=False, float_format="%.7g")


if __name__ == "__main__":
    with closing(sqlite3.connect(source().as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        run(db)
