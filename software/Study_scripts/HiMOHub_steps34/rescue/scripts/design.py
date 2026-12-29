from pathlib import Path
import hashlib, csv


def read(t):
    return list(csv.DictReader(open(t), delimiter="\t"))


def write(t, v):
    with open(t, "w") as f:
        w = csv.DictWriter(f, fieldnames=list(v[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(v)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def origin(name):
    p = Path("sources") / name
    return dict(file_id=digest(p), sha256=digest(p), filename=name, bytes=p.stat().st_size)


nmo = "41467_2020_16625_MOESM11_ESM.xlsx"
oc = "metabolites-12-01294-s001.zip"


def main():
    orig = [
        dict(project="PMC/PMC7275086", **origin(nmo), disposition="whole blood counts"),
        dict(
            project="PMC/PMC9786753", **origin(oc), disposition="salivary metabolite concentrations"
        ),
    ]
    write("staged.tsv", orig)
    Path("work/array_map.tsv").write_text("platform\tfeature\tsymbol\n")
    rows = read("nmo_samples.tsv")
    assert {r["source_treatment"] for r in rows} == {"NA", "Ritux", "Rtux", "Other"}
    ss = []
    plans = []
    for opt, n in [("AQP4", 26), ("Ritux", 15), ("Other", 10)]:
        k = "PMC7275086__" + opt
        take = [
            r
            for r in rows
            if r["antibody"] == "HC"
            or (r["antibody"] == "AQP4" and (opt == "AQP4" or r["source_treatment"] == opt))
        ]
        assert len(take) == n + 18 and len(set(r["sample_id"] for r in take)) == len(take)
        ss.extend(
            dict(contrast=k, arm="control" if r["antibody"] == "HC" else "case", **r) for r in take
        )
        plans.append(
            dict(
                contrast=k,
                project=orig[0]["project"],
                disease_id="04.02",
                tissue="whole blood",
                role="tissue_check" if opt == "AQP4" else "sensitivity",
                block_id="block_PMC7275086",
                group1="AQP4+ NMOSD" + ("" if opt == "AQP4" else " (" + opt + ")"),
                group0="healthy",
                n1=n,
                n0=18,
                unit="donor",
                platform="bulk RNA-seq GRCh38",
                assay="counts",
                transform="TMM voom",
                covariates="none",
                notes="MOG+ excluded. Treatment and recruitment site may confound. Original therapy labels retained.",
                file_id=orig[0]["file_id"],
            )
        )
    write("design.tsv", plans)
    write("work/samples.tsv", ss)


if __name__ == "__main__":
    main()
