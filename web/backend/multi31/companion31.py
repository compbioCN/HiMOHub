"""Companion assays for two bulk registry records. No changes to the original registry."""

from base31 import *
import tracks31


def beta():
    r = files(1046)[0]
    assert R[r.idx]["platform"] == ["GPL13534"]
    probes, x, labels = series(r)
    good = np.array([bool(re.fullmatch("cg[0-9]+", v)) for v in probes])
    y = x[good]
    assert y.shape[1] == 14 and y.shape[0] > 100000 and np.nanmin(y) >= 0 and np.nanmax(y) <= 1
    save(
        1046,
        "cpg",
        y,
        probes[good],
        "DNA methylation · human CD14 cells",
        "Methylation beta (0–1)",
        "GSM columns",
        r.name,
        labels,
        notes="Companion assay on GPL13534. Values quantify methylation at deposited CpG sites, not gene expression.",
    )


def strand():
    jobs = [(475, x.name, x.path, x.file_id) for k, x in tracks31.chrom(475) if k == "bw"]
    assert len(jobs) == 26
    with get_context("fork").Pool(7) as p:
        p.map(tracks31.gettrack, jobs, chunksize=1)
    assert all((tracks31.B / (x[3] + ".npy")).exists() for x in jobs)

    def encode(i, tag, a, names, title, scale, units, origin, labs, notes):
        labels = [v.split("_")[0] + " · " + v.split(".")[-2] for v in labs]
        assert len(set(labels)) == 26 and len(set(t.split()[0] for t in labels)) == 13
        save(
            i,
            tag,
            a,
            names,
            "Strand coverage · 100 kb windows",
            scale,
            units,
            origin,
            labels,
            notes
            + " Each of 13 GSM accessions contributes a positive and a negative strand. These 26 tracks do not represent 26 participants or gene-level counts.",
        )

    original = tracks31.save
    try:
        tracks31.save = encode
        tracks31.make(475)
    finally:
        tracks31.save = original


def verify_arrow():
    r = next(r for r in files(1994) if r.name.endswith(".rds.gz"))
    with gzip.open(r.path, "rb") as f, gzip.GzipFile(fileobj=f) as nested:
        z = nested.read()
    assert b"ArchRProject" in z and b"Lesional.arrow" in z
    manifest = (A / "source_registry/tables/manifest.tsv").read_text()
    if "lesional.arrow" in manifest.lower() or any("lesional.arrow" in t.lower() for t in src.name):
        raise ValueError("The linked file is now listed. Review before updating the archive.")
    print(
        "1994: The ArchR project references Lesional.arrow. The associated Arrow file is absent from the local study files and download manifest."
    )


def verify(i, key):
    p = OUT / (str(i) + "_" + key)
    m = json.loads((p / "info.json").read_text())
    a = np.load(p / "matrix.npy")
    assert a.shape == (m["m"], m["n"]) and np.isfinite(a).sum() == m["values"]
    assert (p / "names.txt").read_text().count("\n") == m["m"]
    print(i, m["unit"], m["m"], m["n"], len(m["variance"]))


if __name__ == "__main__":
    strand()
    verify(475, "bw")
    beta()
    verify(1046, "cpg")
    verify_arrow()
