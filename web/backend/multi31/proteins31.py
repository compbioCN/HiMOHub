from base31 import *
import sqlite3, subprocess
from openpyxl import load_workbook


def run(i):
    def get(pattern="", j=0):
        return next(x for x in files(i) if pattern in x.name)

    def book(r):
        return io.BytesIO(Path(r.path).read_bytes())

    def xl(r, *a, **kw):
        return pd.read_excel(book(r), *a, **kw)

    def frame(
        t, name, source, scale="Deposited abundance", tag="main", unit="assay columns", note=""
    ):
        t = t.copy()
        t = t.apply(pd.to_numeric, errors="coerce")
        t = t.dropna(axis=0, how="all").dropna(axis=1, how="all")
        assert t.size and t.shape[1] >= 1
        save(
            i,
            tag,
            t.to_numpy("d"),
            t.index.values,
            name,
            scale,
            unit,
            source,
            notes=note
            or "Values retain the source scale. Replicates or QC channels may be present. Column counts are not participant counts.",
        )

    def name(t, j, k=None):
        return (
            t.iloc[:, j].fillna("").astype(str)
            if k is None
            else (t.iloc[:, j].fillna("").astype(str) + " · " + t.iloc[:, k].fillna("").astype(str))
        )

    if i == 1776:
        r = get()
        t = pd.read_csv(r.path)
        t["marker"] = t["olink.assay"] + " · " + t["olink.assay_id"]
        frame(
            t.pivot(index="marker", columns="sample.sampleKitGuid", values="olink.NPX_norm"),
            "Olink · normalized",
            r.name,
            "NPX",
        )
    elif i == 1777:
        r = get("processed_data")
        t = read(r.path)
        t.index = name(t, 0, 1)
        frame(t.iloc[:, 2:], "Protein array", r.name, "Cy3 signal")
    elif i == 1779:
        r = get("_GEO.")
        t = read(r.path)
        t.index = name(t, 0, 1)
        frame(t.iloc[:, 5:], "Binding array", r.name, "Source signal")
    elif i == 1783:
        r = get(".xlsx")
        t = xl(r, header=3)
        u = t[t.iloc[:, 0].astype(str).str.match("^Sample ")]
        u = u[~u.iloc[:, 0].duplicated(keep="last")]
        frame(
            u.iloc[:, 1:93].T,
            "Olink · aligned plates",
            r.name,
            "NPX",
            note="Final plate values per sample label. Bridge controls are excluded.",
        )
    elif i == 1784:
        r = get("_matrix")
        t = read(r.path)
        t.index = name(t, 2, 0)
        frame(t.iloc[:, 3:], "Antigen reactivity", r.name, "MFI")
    elif i == 1793:
        r = get("xlsx")
        t = xl(r, header=16)
        t.index = name(t, 0, 1)
        frame(t.iloc[:, 18:100], "Mixed MS and controls", r.name, "Antigen signal")
    elif i == 1794:
        r = get()
        c = sqlite3.connect("file:" + r.path + "?mode=ro&immutable=1", uri=True)
        t = pd.read_sql(
            "select Assay||' · '||OlinkID||' · '||UniProt marker,sample_id,NPX from data_olink", c
        )
        c.close()
        frame(
            t.pivot(index="marker", columns="sample_id", values="NPX"),
            "IBDome · Olink",
            r.name,
            "NPX",
        )
    elif i == 1795:
        r = get("OLINK")
        h = tarfile.open(r.path)
        t = pd.read_excel(io.BytesIO(h.extractfile("Olink_396.10_data.xlsx").read()), index_col=0)
        frame(t, "Olink · quant", r.name)
    elif i == 1796:
        r = get()
        h = zipfile.ZipFile(r.path)
        t = pd.read_csv(h.open("SOMASCAN_RAW_RFU_5k.csv"), index_col=0)
        frame(t.T, "SomaScan", r.name, "RFU")
    elif i == 1797:
        r = get()
        t = xl(r, sheet_name="Figure 6", header=None)
        a = t.iloc[10:, 1:6].apply(pd.to_numeric, errors="coerce")
        v = a.to_numpy().T.ravel()
        frame(
            pd.DataFrame([v], index=["IL15"]),
            "Figure 6C · IL-15",
            r.name,
            "Published signal",
            unit="observations",
        )
    elif i in [1798, 1829]:
        r = get()
        t = xl(r)
        if i == 1798:
            t.index = name(t, 2, 0)
            frame(t.iloc[:, 3:], "ImmunAID · proteins", r.name, "Source abundance")
        else:
            frame(t.iloc[:, 5:].T, "ImmunAID · flow", r.name, "Cell population measures")
    elif i == 1799:
        q = []
        for r in files(i):
            if not r.name.endswith("gz"):
                continue
            x = [s.rstrip().split("\t") for s in gzip.open(r.path, "rt") if s.startswith("PRT\t")]
            t = pd.DataFrame(x)
            q.append(pd.to_numeric(t[10], errors="coerce").groupby(t[1]).sum(min_count=1))
        frame(pd.concat(q, axis=1), "mzTab · spectrum matches", "PRIDE mzTab", "PSM count")
    elif i == 1800:
        r = get()
        t = pd.read_csv(r.path, header=2, encoding_errors="replace")
        t.index = name(t, 0)
        frame(t.iloc[:, 9:], "Protein groups", r.name, "Normalized abundance")
    elif i in [1801, 1812]:
        for r in files(i):
            if "pg_matrix" in r.name or "unique_genes_matrix" in r.name:
                t = read(r.path)
                group = "pg_matrix" in r.name
                t.index = name(t, 2, 0) if group else name(t, 0)
                frame(
                    t.iloc[:, 4 if group else 1 :],
                    "Protein groups" if group else "Unique genes",
                    r.name,
                    tag="pg" if group else "ug",
                )
    elif i == 1803:
        r = get()
        z = zipfile.ZipFile(r.path)
        t = pd.read_csv(z.open(next(j for j in z.namelist() if j.endswith(".txt"))))
        frame(
            t.pivot_table(
                index=["Protein.Name", "Peptide.Sequence", "Isotope.Label"],
                columns="Replicate.Name",
                values="Area",
                aggfunc="sum",
            ),
            "Targeted peptides",
            r.name,
            "Summed fragment area",
            unit="runs",
            note="Sum over reported fragment transitions for a peptide and isotope in a run. Peptide rows do not measure whole-protein concentration.",
        )
    elif i == 1804:
        r = get("Table12")
        t = xl(r, header=None)
        x = t.iloc[14:, 12:].copy()
        x.index = name(t, 0).iloc[14:]
        frame(x, "Protein groups", r.name, "Spectral counts")
    elif i == 1805:
        r = get("combined")
        t = read(r.path)
        t.index = name(t, 5, 3)
        frame(t.filter(regex=r" Total Intensity$"), "Protein groups", r.name, "Total intensity")
    elif i == 1806:
        r = get()
        for j, title in enumerate(["Tears", "Saliva"]):
            t = xl(r, sheet_name=j + 1, header=2)
            t.index = name(t, 0)
            frame(
                t.filter(regex=r"^Intensity [HL] "),
                title,
                r.name,
                "Isotope intensity",
                title,
                "channels",
            )
    elif i in [1807, 1809]:
        r = get()
        t = read(zipfile.ZipFile(r.path).open("txt/proteinGroups.txt") if i == 1807 else r.path)
        t = t[(t["Reverse"] != "+") & (t["Potential contaminant"] != "+")]
        t.index = t["Gene names"].astype(str) + " · " + t["Majority protein IDs"].astype(str)
        frame(
            t.filter(regex="^LFQ intensity "),
            "MaxQuant · protein groups",
            r.name,
            "LFQ intensity",
            note="Decoys and potential contaminants excluded. Exported zeros can indicate lack of quantification.",
        )
    elif i in [1808, 1814, 1816]:
        for r in files(i):
            if not ("PSM" in r.name or "MasterProteins" in r.name or "_MS" in r.name):
                continue
            b = load_workbook(book(r), read_only=True, data_only=True)
            sh = b.worksheets[0]
            rows = sh.values
            h = list(next(rows))
            for pat, scale in [
                ("Abundances (Normalized):", "Normalized abundance"),
                ("Abundance:", "Abundance"),
                ("Abundance Ratio:", "Abundance ratio"),
            ]:
                col = [j for j, s in enumerate(h) if str(s).startswith(pat)]
                if col:
                    break
            assert col, h[-1]
            ii = h.index("Accession")
            data = []
            for row in rows:
                if (
                    len(row) > ii
                    and row[ii]
                    and (i != 1814 or row[h.index("Master")] == "Master Protein")
                ):
                    data.append([row[ii]] + [row[j] if j < len(row) else None for j in col])
            frame(
                pd.DataFrame(data).set_index(0),
                r.name.split(".")[0][:40],
                r.name,
                scale,
                "p" + r.file_id[:7],
                "channels" if scale != "Abundance ratio" else "ratios",
            )
    elif i in [1810, 1818]:
        r = get("Annotation" if i == 1818 else "identified")
        t = xl(r) if i == 1818 else pd.read_table(r.path, encoding_errors="replace")
        t.index = name(t, 2, 0)
        frame(t.filter(regex="^Intensity "), "Protein intensity", r.name, "Intensity")
    elif i == 1811:
        r = get("xls")
        t = pd.read_table(r.path, skiprows=47, encoding_errors="replace", on_bad_lines="skip")
        t = t.dropna(subset=["MS/MS sample name", "Protein accession numbers"])
        t["v"] = pd.to_numeric(t["Total spectrum count"], errors="coerce")
        frame(
            t.pivot_table(
                index="Protein accession numbers",
                columns="MS/MS sample name",
                values="v",
                aggfunc="sum",
            ),
            "Protein spectra",
            r.name,
            "Spectrum count",
            "tot",
            "runs",
        )
    elif i == 1813:
        r = get()
        z = zipfile.ZipFile(r.path)
        q = []
        for j in z.namelist():
            if not j.endswith("/protein.tsv") or j.startswith("__"):
                continue
            t = read(z.open(j))
            q.append(
                pd.to_numeric(t["Total Intensity"], errors="coerce")
                .groupby(t["Gene"].astype(str) + " · " + t["Protein ID"].astype(str))
                .sum(min_count=1)
            )
        frame(pd.concat(q, axis=1), "Protein intensity", r.name, "Total intensity", unit="runs")
    elif i == 1815:
        r = get()
        t = pd.read_csv(r.path, sep=";")
        t.index = name(t, 3, 2)
        frame(t.filter(regex=r"\.PG\.Quantity$"), "DIA · protein groups", r.name, "PG quantity")
    elif i == 1817:
        r = get("Table2")
        for j in range(2):
            t = xl(r, header=None, sheet_name=j)
            t.index = name(t, 0)
            frame(
                t.iloc[3:, 1:],
                ["Before treatment", "After treatment"][j],
                r.name,
                tag="time" + str(j),
            )
    elif i == 1819:
        r = get("xlsx")
        t = xl(r, sheet_name=2)
        t.index = name(t, 1, 0)
        v = t.filter(regex=r"missing \(%\)")
        frame(
            v,
            "Missing values by clinical group",
            r.name,
            "Missing fraction",
            "missing",
            "group summaries",
            "The source reports missingness only. No individual protein abundances are available.",
        )
    elif i == 1820:
        r = get()
        t = xl(r)
        t.index = name(t, 3, 1)
        frame(t.filter(regex="^C21002-"), "Mass spectrometry", r.name, "Intensity")
    elif i in [3128, 3129]:
        for r in files(i):
            if "06.xlsx" in r.name:
                continue
            t = xl(r)
            t.index = (
                t["MS2.name"].fillna(t["MS1.name"]).fillna(t["mz"]).astype(str)
                if i == 3128
                else name(t, 1, 0)
            )
            frame(
                t.iloc[:, 14 if i == 3128 else 2 :],
                r.name[:-5],
                r.name,
                "Source abundance",
                "om" + r.file_id[:8],
            )


def go(i):
    try:
        run(i)
    except Exception as ex:
        print("FAIL", i, str(ex)[:120], traceback.format_exc()[-220:], flush=True)


if __name__ == "__main__":
    with get_context("fork").Pool(9) as pool:
        pool.map(go, list(range(1776, 1821)) + [1829, 3128, 3129], chunksize=1)
