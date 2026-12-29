"""Only unambiguous author-reported effects and peak scores. No new testing."""

from methyl import human
from rescue import *
import xml.etree.ElementTree as et


def report():
    r = next(df[(df.idx == 1819) & df.ext.eq("docx")].itertuples())
    with zipfile.ZipFile(r.path) as z:
        s = et.fromstring(z.read("word/document.xml"))
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    assert "log2-transformed, median-normalized intensities" in "".join(s.itertext())
    t = s.findall(".//w:tbl", ns)[-1]
    a = [
        [
            "".join(z.text or "" for z in cell.findall(".//w:t", ns))
            for cell in row.findall("./w:tc", ns)
        ]
        for row in t.findall("./w:tr", ns)
    ]
    assert len(a) == 17 and a[0][1] == "Protein" and a[0][4] == "Median difference (S3−S2)"
    keys = [c[1] for c in a[1:]]
    values = [float(c[4]) for c in a[1:]]
    assert len(set(keys)) == 16 and np.isfinite(values).all()
    publish(
        r,
        keys,
        values,
        "Submitted protein contrasts",
        "S3 minus S2 median log2 intensity",
        "Author-reported differences in median log2-normalized intensity for a selected 16-protein panel. Sepsis-only subtypes S3 and S2. Final table of Table1.docx. No sample-level matrix.",
    )


def chip():
    for r in human([2127, 2163]).itertuples():
        d = pd.read_table(r.path, keep_default_na=False, dtype=str)
        if r.idx == 2127:
            assert "annotated_hg38" in r.name
            k = (
                d["Gene Name"].ne("")
                & d["Gene Name"].ne("NA")
                & d["Nearest Ensembl"].str.startswith("ENSG")
            )
            labels = d.loc[k, "Gene Name"].to_numpy()
            scores = d.loc[k, "Peak Score"].to_numpy(dtype=float)
            if len(labels) > 0:
                publish(
                    r,
                    labels,
                    scores,
                    "Annotated peak scores",
                    "H3K4me3 peak score by nearby gene",
                    "Submitted peak scores for hg38 intervals with an annotated nearby Ensembl gene. Each peak is a separate row. Repeated gene symbols are retained. The scores do not measure gene expression.",
                )
        else:
            cols = [k for k in d if k.endswith("_Log_foldChange")]
            assert len(cols) == 3
            loc = d.chr + ":" + d.start + "-" + d.stop
            identifiers = []
            vals = []
            for k in cols:
                f = pd.to_numeric(d[k], errors="coerce")
                ok = np.isfinite(f)
                identifiers.extend((loc[ok] + " " + k.removesuffix("_Log_foldChange")).tolist())
                vals.extend(f[ok].tolist())
            assert len(identifiers) == len(set(identifiers))
            publish(
                r,
                identifiers,
                vals,
                "Submitted MEDIPS contrasts",
                "Reported log fold change per region and comparison",
                "Each feature combines the deposited genomic interval with its comparison name. Original sign convention retained. No cross-build mapping or differential reanalysis.",
            )


if __name__ == "__main__":
    report()
    chip()
