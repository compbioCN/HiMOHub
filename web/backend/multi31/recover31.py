from base31 import *
import subprocess


def recover(i):
    if i > 2164:
        r = files(i)[0]
        cols = ["variant_id", "chromosome", "base_pair_location", "p_value"]
        batches = []
        for t in pd.read_table(
            r.path, usecols=cols, dtype={"variant_id": str, "chromosome": str}, chunksize=500000
        ):
            t.p_value = pd.to_numeric(t.p_value, errors="coerce")
            t = t[t.p_value.between(0, 1) & t.variant_id.notna()]
            batches.append(t.nsmallest(25000, "p_value"))
        x = pd.concat(batches).nsmallest(25000, "p_value")
        save(
            i,
            "variants",
            x[["p_value"]],
            x.variant_id
            + " · "
            + x.chromosome.fillna("?")
            + ":"
            + x.base_pair_location.fillna("?").astype(str),
            "Top source variants",
            "Variant P value",
            "statistics",
            r.name,
            ["P"],
            notes="Strongest 25,000 source associations with a variant ID and valid P. Coordinates use the original file. No harmonized gene assignment.",
        )
    elif i == 2127:
        u = [r for r in files(i) if "annotated" in r.name]
        z = pd.concat([read(r.path)["Gene Name"].value_counts() for r in u], axis=1).fillna(0)
        save(
            i,
            "peak",
            z,
            z.index,
            "Nearest genes · hg38",
            "Annotated peaks",
            "tracks",
            "Deposited nearest-gene labels",
            [r.name.split("_")[0] for r in u],
            notes="One track per source. A peak assignment does not establish regulation.",
        )
    elif i == 1802:
        r = files(i)[0]
        a = pd.read_excel(
            io.BytesIO(
                subprocess.check_output(
                    [
                        "bsdtar",
                        "-xOf",
                        r.path,
                        "manuscript data/Additional file/Additional file.xlsx",
                    ]
                )
            )
        )
        u = a.filter(regex="P-value|_FC").apply(pd.to_numeric, errors="coerce")
        save(
            i,
            "author",
            u,
            a.Gene.fillna("") + " · " + a.Accession.astype(str),
            "Reported protein contrasts",
            "Source FC and P",
            "statistics",
            r.name,
            u.columns,
            notes="Published subset of differential proteins. Unreported proteins cannot be inferred from this table.",
        )
    elif i == 1784:
        r = files(i)[1]
        a = read(r.path)
        save(
            i,
            "mfi",
            a.iloc[:, 3:].apply(pd.to_numeric, errors="coerce"),
            a.Antigen.astype(str) + " · " + a.ID_REF.astype(str),
            "Antigen reactivity",
            "MFI",
            "assay columns",
            r.name,
        )
    elif i == 1809:
        r = files(i)[0]
        t = read(r.path)
        t = t[(t["Reverse"] != "+") & (t["Potential contaminant"] != "+")]
        save(
            i,
            "lfq",
            t.filter(regex="^LFQ intensity "),
            t["Majority protein IDs"],
            "MaxQuant · protein groups",
            "LFQ intensity",
            "assay columns",
            r.name,
            notes="Decoys and potential contaminants excluded. Source zeros may indicate lack of quantification.",
        )
    elif i == 1830:
        r = files(i)[1]
        x = pd.read_csv(r.path)
        t = x.pivot_table(
            index="Gene", columns=["Donor_ID", "Condition"], values="Ct", aggfunc="mean"
        )
        save(
            i,
            "qpcr",
            t,
            t.index,
            "Paired study · qPCR",
            "Mean Ct",
            "donor visits",
            r.name,
            notes="Companion qPCR assay only. Technical replicates averaged. Ct is inversely related to abundance.",
        )
    elif i == 1797:
        r = files(i)[0]
        t = pd.read_excel(r.path, sheet_name=5, header=None)
        a = t.iloc[10:31, 1:6].apply(pd.to_numeric, errors="coerce")
        v = a.to_numpy().T.ravel()
        save(
            i,
            "main",
            v[np.isfinite(v)][None, :],
            ["IL15"],
            "Figure 6C · IL-15",
            "Published signal",
            "observations",
            r.name,
            overwrite=True,
        )
    elif i == 1804:
        r = files(i)[0]
        t = pd.read_excel(r.path, header=None)
        for j in (0, 1):
            x = (
                t.iloc[14:, 12 + 118 * j : 129 + 118 * j]
                .apply(pd.to_numeric, errors="coerce")
                .dropna(how="all")
            )
            save(
                i,
                "main" if not j else "norm",
                x,
                t.iloc[x.index, 0].fillna(""),
                "Protein groups · " + ("normalized" if j else "raw"),
                "Spectral counts",
                "runs",
                r.name,
                overwrite=True,
            )


def do(i):
    try:
        recover(i)
    except:
        print(i, traceback.format_exc()[-350:], flush=True)


if __name__ == "__main__":
    with get_context("fork").Pool(7) as p:
        p.map(
            do,
            [
                1797,
                1804,
                1830,
                1784,
                1809,
                1802,
                2127,
                2167,
                2170,
                2174,
                2206,
                2207,
                2208,
                2209,
                2214,
                2218,
            ],
            chunksize=1,
        )
