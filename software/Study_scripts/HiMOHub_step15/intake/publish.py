from ingest import *
import zipfile


def kind(x):
    i = x["idx"]
    s = x["source"].lower()
    a = x["assay"]
    if i == 1773:
        return "Spatial morphology and RNA counts"
    if i == 1830:
        return "Targeted qPCR"
    if i == 1670:
        return "Targeted qPCR"
    if i == 1793:
        return "Antigen array probes"
    if i in (750, 751, 752, 753, 769, 770, 1511, 1566, 1509):
        return "Array features"
    if i == 1540 and "every_alignment" in s:
        return "Transcript abundance"
    if i == 689:
        return "Immune receptor V calls"
    if i == 755:
        return "Targeted qPCR"
    if i == 1772:
        return "Olink protein panel"
    if i == 1775:
        return "Spatial imaging targets"
    if i == 1779:
        return "Peptide probes"
    if i == 1796:
        return "SomaScan aptamers"
    if i == 1836 or i in (1735, 1721, 1759, 1715):
        return "RNA expression matrix"
    if (
        i
        in [
            754,
            756,
            757,
            758,
            759,
            760,
            761,
            763,
            765,
            766,
            767,
            768,
            917,
            975,
            1471,
            1472,
            1473,
            1512,
            1531,
        ]
        or x["kind"] == "Array probe set signals"
    ):
        return "Array features"
    if i in (1684, 1685, 1668):
        return "Targeted qPCR"
    if a == "Small RNA" or i in (1666, 493, 660):
        if "circrna" in s or i in (493, 660, 1618):
            return "Circular RNA"
        if "mrna_lncrna" in s:
            return "mRNA and lncRNA"
        if "lnc" in s:
            return "Long noncoding RNA"
        if "mrna" in s or "messengerrna" in s:
            return "mRNA"
        if "mirna" in s or i in (1520, 1607):
            return "miRNA"
        if "trf" in s or i in (1616, 1620):
            return "tRNA fragments"
        if i in (1527, 1564, 1574, 1585, 1609):
            return "RNA expression"
        if i == 1655:
            return "Exon counts"
    return a


def publish():
    f = files()
    eligible = f.query("category=='result' and not excluded")
    source = {(r.idx, r.file_id): r for r in eligible.itertuples()}
    records = []
    mapping = {}
    results = {}
    excluded = []
    for p in sorted((here / "record").glob("*.json")):
        x = json.loads(p.read_text())
        i = x["idx"]
        k = x["key"]
        a = x["assay"]
        r = source[(i, x["file_id"])]
        assert (r.project, r.assay, r.name) == (x["project"], a, x["source"])
        reason = ""
        if i == 1046:
            reason = "CpG probe identifiers, registered as expression array"
        elif i == 1768:
            reason = "Mixed species or single-cell assay in spatial registry"
        elif i == 1668 and not x["source"].lower().startswith("sample"):
            reason = "Combined matrix has a different schema"
        elif i == 1735 and not x["selection"].startswith("Count matrix"):
            reason = "Contains annotation columns"
        elif i == 1779 and not x["kind"].startswith("Peptide"):
            reason = "Peptide probe ID conversion required"
        elif i in (1618, 1620) and not x["selection"].startswith("Selected"):
            reason = "Mixed columns"
        elif re.search(r"\bcg\d{7,8}\b|ENSMUSG\d+", x["top"]):
            reason = "CpG or nonhuman identifiers"
        if reason:
            excluded.append(dict(idx=i, file_id=r.file_id, reason=reason))
            continue
        assert re.fullmatch(r"[0-9]+_[a-f0-9]{16}", k) and k not in mapping
        assert (
            x["features"] >= 3
            and x["columns"] > 0
            and x["observed"] >= x["features"]
            and x["top"]
            and x["method"]
            and x["selection"]
        )
        assert "/" not in x["source"] and "\\" not in x["source"]
        x["measurement"] = kind(x)
        if i in (1735, 1721, 1759, 1715, 1836):
            x["kind"] = "RNA matrix means"
        if i in (975, 1471, 1472, 1473, 1512):
            x["kind"] = "Array probe set signals"
        if i == 689:
            x["kind"] = "Receptor V-call support"
        if i == 1668:
            x["kind"] = "Target delta Ct"
        if i == 1779:
            assert x["measurement"] == "Peptide probes"
        if i == 1773:
            g = np.load(here / "detail" / (k + ".npz"), allow_pickle=False)
            x["top"] = ", ".join(
                q + " (" + format(v, ".4g") + ")" for q, v in zip(g["feature"], g["mean"])
            )
            x["method"] = (
                "Measurements in source units averaged over segmented objects. Values are listed in file order. No protein quantification in this table."
            )
        if i == 975:
            x["method"] += (
                " The text and CHP formats for the same GSM are alternate deposits and should not be pooled."
            )
        if i == 1738:
            x["method"] += " Segment and transcript files from the same field are separate views."
        if i == 1576 and "Paneth" in x["source"]:
            raise RuntimeError("mouse file rejected")
        path = "detail/" + k + ".npz"
        with zipfile.ZipFile(here / path) as z:
            assert set(z.namelist()) == {
                c + ".npy" for c in ["feature", "n", "mean", "minimum", "maximum", "sd_population"]
            }
        mapping[k] = path
        records.append(x)
        results.setdefault(str(i), []).append(x)
    dt = pd.DataFrame(records)
    assert not dt["file_id"].duplicated().any()
    dt.to_csv(here / "metrics.tsv", index=False, sep="\t")
    dt.groupby("measurement").agg(
        projects=("idx", "nunique"), files=("idx", "size"), feature_rows=("features", "sum")
    ).to_csv(here / "measurements.tsv", sep="\t")
    stats = dt.groupby("assay").agg(
        projects=("idx", "nunique"), files=("idx", "size"), feature_rows=("features", "sum")
    )
    stats.to_csv(here / "coverage.tsv", sep="\t")
    print(stats)
    pd.DataFrame(excluded).to_csv(here / "excluded.tsv", sep="\t", index=False)
    summary = dict(
        eligible_registration_projects=int(f.idx.nunique()),
        projects_with_nonexcluded_result_file=int(eligible.idx.nunique()),
        published_projects=len(results),
        files=len(mapping),
        npz_bytes=sum((here / p).stat().st_size for p in mapping.values()),
        unique_keys=True,
        unique_file_ids=True,
        reviewed_npz_fields=["feature", "n", "mean", "minimum", "maximum", "sd_population"],
    )
    print(summary)
    missing = (
        f[~f.idx.isin(dt.idx)]
        .drop_duplicates("idx")[["idx", "project", "assay"]]
        .sort_values("idx")
    )
    missing["files_in_scope"] = (
        missing.idx.map(eligible.groupby("idx").size()).fillna(0).astype(int)
    )
    reasons = {
        443: "Mouse feature identifiers in human registration",
        1046: "CpG array under microarray registry. Route to DNA methylation",
        1768: "Mixed species or single-cell data. Resolve study scope and atlas membership",
        1769: "Non-spatial single-nucleus H5AD. Use frozen named atlas mask",
        1819: "Document reports clustering metrics, no protein matrix",
        1823: "Antibody reference annotation without measurements in scope",
        3125: "Metabolite identification file without filled measurement cells",
    }
    for ix in [1697, 1700, 1741, 1747, 1758]:
        reasons[ix] = "Embedded 10X HDF5 or Matrix Market output. Route to spatial matrix workflow"
    for ix in [1821, 1822, 1825]:
        reasons[ix] = "Cell barcode data. Require atlas identity linkage and CITE-specific workflow"
    missing["reason"] = [
        reasons.get(
            i,
            "No result file in the allowed format set"
            if n == 0
            else "No validated extraction recipe",
        )
        for i, n in zip(missing.idx, missing.files_in_scope)
    ]
    missing.to_csv(here / "unresolved.tsv", sep="\t", index=False)
    savejs(here / "download_map.json", mapping)
    savejs(here / "qa.json", summary)
    savejs(here / "intake.json", results)


if __name__ == "__main__":
    publish()
