from profiles_base14 import *
import gzip, csv

z = pd.DataFrame(json.load(open("profiles.json")))
u = (
    z[z["platform"].str.startswith("GPL") | z.platform.eq("NCBI")]
    .groupby(["assay", "platform"])
    .first()
    .reset_index()
)
r = u.groupby("assay").head(4)
details = []
for i in r.itertuples():
    path = f.set_index("file_id").loc[i.source_file_id, "path"]
    if isinstance(path, pd.Series):
        path = path.iloc[0]
    with gzip.open(path, "rt", errors="replace") as h:
        if i.platform != "NCBI":
            for line in h:
                if line.startswith("!series_matrix_table_begin"):
                    break
        ids = next(h).rstrip().split("\t")
        if len(ids) - 1 != i.samples:
            continue
        with np.load(P / "cache" / (i.key + ".npz"), allow_pickle=False) as d:
            names = d["feature"]
            for row in csv.reader(h, delimiter="\t"):
                hit = np.flatnonzero(names == row[0].encode())
                if not len(hit):
                    continue
                try:
                    vals = np.array(row[1:], float)
                except ValueError:
                    continue
                if not np.isfinite(vals).all():
                    continue
                m = np.mean(vals)
                med = np.median(vals)
                std = np.std(vals, ddof=1)
                iqr = np.diff(np.percentile(vals, [25, 75]))[0]
                yy = [d[k][hit[0]] for k in ["mean", "median", "sd", "iqr"]]
                assert np.allclose([m, med, std, iqr], yy, atol=1e-8, rtol=1e-7)
                details.append(
                    dict(
                        project=i.project,
                        platform=i.platform,
                        feature=row[0],
                        n=len(vals),
                        max_abs_error=max(abs(np.array([m, med, std, iqr]) - yy)),
                    )
                )
                break
dq = pd.DataFrame(details)
dq.to_csv(P / "profiles_source_check.tsv", sep="\t", index=False)
print(len(dq), dq.max_abs_error.max())
