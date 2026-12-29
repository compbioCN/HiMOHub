from base31 import *


def idx(v):
    return next(x["idx"] for x in R if x["project"] == v)


def put(i, k, z, labels, name, scale, unit, ref, note=""):
    save(i, k, np.asarray(z, dtype=float), labels, name, scale, unit, ref, notes=note)


def metabol():
    f = read(M / "features.tsv.gz").set_index("feature_key")
    for s in read(M / "assays.tsv").itertuples():
        a = np.load(M / "input" / (s.file_id[:16] + ".npz"))
        labels = f.loc[a["feature_keys"]]
        t = [
            (" · ".join(dict.fromkeys(str(e) for e in [l.display_label, l.feature, l.hmdb] if e)))
            for l in labels.itertuples()
        ]
        i = idx(s.project)
        if i == 3125:
            import final_clean31

            final_clean31.rectify()
            continue
        put(
            i,
            "m" + s.file_id[:9],
            a["values"],
            t,
            s.file[:50] + (" · " + s.ion_mode if s.ion_mode else ""),
            s.raw_unit or "Deposited abundance",
            "assay columns",
            s.file,
            "Includes the deposited assay columns, which may contain controls, replicates or pooled QC. Annotations are reported feature labels.",
        )


def ecology():
    for fn in T.glob("*.npz"):
        x = np.load(fn)
        k = fn.stem
        if "taxonomy" in k:
            put(
                3146 if k[:3] == "ERP" else 3147,
                "tax" + k.split("_")[-2],
                x["counts"].T,
                x["taxa"],
                k.split("_")[-2] + " taxonomy",
                "Taxonomic counts",
                "runs",
                k,
            )
        if k.startswith("atac_"):
            put(
                1999 if k == "atac_277496" else idx("GEO/GSE280714"),
                k,
                x["counts"].T,
                x["symbol"],
                "ATAC · promoter counts",
                "Peak-associated counts",
                "libraries",
                k,
            )
        if k == "IBDome_16S":
            put(
                1794,
                "micro",
                x["genus"].T,
                x["labels"],
                "16S · genus",
                "Genus counts",
                "samples",
                k,
            )
        if k == "MASH_16S":
            put(3145, "asv", x["counts"].T, x["asv"], "16S · ASVs", "ASV counts", "samples", k)
    m = pd.read_table(T / "gsa_genus.tsv.gz", index_col=0)
    put(3148, "genus", m.values, m.index, "16S · genus", "Genus counts", "samples", "GSA CRA003232")
    x = read(T / "repertoire_libraries.tsv")
    for (pr, ch, un), h in x.groupby(["project", "chain", "unit"]):
        if not any(v["project"] == pr for v in R):
            continue
        i = next((v["idx"] for v in R if v["project"] == pr and v["assay"] == "TCR / BCR"), idx(pr))
        l = h.iloc[:, 6:].apply(pd.to_numeric, errors="coerce").dropna(how="all", axis=1)
        put(
            i,
            "cl" + hashlib.sha1((pr + ch + un).encode()).hexdigest()[:7],
            l.values.T,
            l.columns,
            ch + " · repertoire",
            "Library metrics · " + un,
            "libraries",
            "Repertoire libraries",
            "Clonality and richness by source library. Measurement units vary by feature.",
        )


if __name__ == "__main__":
    metabol()
    ecology()
