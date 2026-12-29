from ingest import *
import subprocess, openpyxl, importlib.util

f = files().query('category=="result" and not excluded')


def extract(r):
    if r.idx == 1670:
        a = pd.read_table(
            r.path,
            skiprows=12,
            encoding_errors="replace",
            usecols=["Sample Name", "Target Name", "Mean DCq", "Mean Adjusted Equivalent Cq"],
        )
        for key in ["Mean DCq", "Mean Adjusted Equivalent Cq"]:
            a[key] = pd.to_numeric(a[key], errors="coerce")
            g = a.pivot_table(
                index="Target Name", columns="Sample Name", values=key, aggfunc="mean"
            )
            if g.shape[0] > 2 and g.shape[1] > 1:
                break
        return accept(
            r,
            g.index,
            num(g),
            "Target " + key,
            "Mean over submitted samples with a measurement. Higher values do not indicate greater target expression.",
            f"Normalized sample results, row 13, {key}. Non-numeric placeholders omitted.",
        )
    if r.idx == 1802:
        b = subprocess.run(
            ["bsdtar", "-xOf", r.path, "manuscript data/Additional file/Additional file.xlsx"],
            capture_output=True,
            check=True,
        )
        w = openpyxl.load_workbook(io.BytesIO(b.stdout), read_only=True, data_only=True)
        ws = w.worksheets[0]
        ws.reset_dimensions()
        df = pd.DataFrame.from_records(ws.values)
        w.close()
        df.columns = df.iloc[0]
        df = df.iloc[1:]
        return accept(
            r,
            df.Accession,
            num(df[["BF_vs_NM_FC"]]),
            "Reported protein fold changes",
            "Deposited fold change ranked by source value. No reanalysis of original contrast.",
            "Additional file.xlsx, all_DEPs_annotation, BF_vs_NM_FC. Selected protein table only.",
        )
    if r.idx == 1773:
        import _duckdb

        fields = ["transcript_counts", "cell_area", "nucleus_area", "nucleus_count"]
        q = _duckdb.connect(":memory:", config={"threads": "1"})
        avail = q.read_parquet(r.path).columns
        fields = [x for x in fields if x in avail]
        arr = q.execute(
            "SELECT " + ",".join(fields) + " FROM read_parquet(?)", [r.path]
        ).fetchnumpy()
        q.close()
        vals = np.vstack([arr[k].astype(float) for k in fields])
        return accept(
            r,
            fields,
            vals,
            "Spatial segmentation measurements",
            "Reported morphology and RNA counts averaged over segmented objects. Deposited measurement units.",
            "Xenium cells.parquet. No marker expression or cell identity assignments. This table contains segmentation and RNA measurements, without protein readouts.",
        )


if __name__ == "__main__":
    d = f[
        (f.idx == 1802)
        | ((f.idx == 1670) & f.name.str.contains("Sample"))
        | ((f.idx == 1773) & (f.name == "cells.parquet"))
    ]
    for r in d.sort_values("idx").itertuples():
        job(r, extract)
