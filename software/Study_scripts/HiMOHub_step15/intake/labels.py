from ingest import *

for r in files().query('category=="result" and not excluded and idx in (1613,1784)').itertuples():
    if r.idx == 1784:
        h = pd.read_table(r.path, encoding_errors="replace", dtype={"ID_REF": str})
        idx = h.ID_REF.astype(str)
        ant = h.Antigen.fillna("").astype(str)
        names = [
            "Probe " + a + (" " + b if b and not re.search("[?\\ufffd]", b) else "")
            for a, b in zip(idx, ant)
        ]
        accept(
            r,
            names,
            num(h.iloc[:, 3:]),
            "Antigen probe MFI",
            "Mean over submitted measurement columns. Ambiguous antigen names shown by probe ID only.",
            "ID_REF and unambiguous Antigen. Measurements start at column 4.",
        )
    elif r.idx == 1613:
        obj = json.loads(
            (here / "record" / (str(r.idx) + "_" + r.file_id[:16] + ".json")).read_text()
        )
        if obj["kind"] == "Small RNA RPM":
            continue
        file = here / "detail" / (obj["key"] + ".npz")
        with np.load(file, allow_pickle=False) as src:
            v = {k: src[k] for k in src.files}
        ids = [s.split(",")[0] + " row " + str(i + 1) for i, s in enumerate(v["feature"])]
        v["feature"] = ids
        y = v["mean"]
        obj["top"] = ", ".join(
            ids[j] + " (" + format(y[j], ".4g") + ")" for j in np.argsort(-y)[:3]
        )
        obj["kind"] = "Small RNA RPM"
        obj["selection"] += (
            " Parent RNA label and retained row index only. Sequence suffix removed."
        )
        np.savez_compressed(file, **v)
        savejs(here / "record" / (obj["key"] + ".json"), obj)
    print(r.idx, "updated")
