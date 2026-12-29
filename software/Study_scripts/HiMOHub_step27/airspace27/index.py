from common import *
from support import partners


def main():
    scope = []
    s = pd.read_pickle(Q / "skin_scope.pkl")
    for (study, dx, group), y in s.groupby(["study", "dx", "group"]):
        scope.append(
            dict(
                study=study,
                dx=dx,
                state=group,
                assay="Skin grids",
                units=y.donor.nunique(),
                sections=len(y),
                observations=y.spots.sum(),
                eligible=y.centers.sum(),
            )
        )
    c = pd.read_pickle(Q / "colon_scope.pkl")
    for (study, dx, group), z in c.groupby(["study", "dx", "group"]):
        scope.append(
            dict(
                study=study,
                dx=dx,
                state=group,
                assay="Colon segmentation",
                units=z.tag.nunique(),
                sections=len(z),
                observations=z.cells.sum(),
                eligible=z.epi.sum(),
            )
        )
    x = write(scope, "scope")
    rows = []
    for tissue, f in [
        ("Gut tissue", M | E),
        ("Skin pairs", M | E),
        ("Bulk validation", partners | {k: E[k] for k in ["Defense", "Gland", "Other defense"]}),
        ("Skin grids", M | E),
    ]:
        for k, v in f.items():
            if tissue == "Skin pairs" and k in ["Gland", "Skin KRT", "IgG", "Keratinocytes"]:
                continue
            if tissue == "Gut tissue" and k in ["Skin KRT", "Keratinocytes"]:
                continue
            if tissue == "Skin grids" and k == "Gland":
                continue
            rows.append(dict(assay=tissue, program=k, genes=v))
    for name, genes in [
        ("LCN2", "LCN2"),
        ("Defense subset", "LCN2 S100A8 S100A9"),
        ("S100 pair", "S100A8 S100A9"),
        ("KRT7", "KRT7"),
        ("S100P", "S100P"),
        ("IgG", "IGHG1 IGHG2"),
        ("IL1B", "IL1B"),
        ("C1Q", "C1QA C1QB"),
        ("Adhesion", "ICAM1 VCAM1"),
        ("Venous", "ACKR1"),
        ("CXCL10", "CXCL10"),
    ]:
        rows.append(dict(assay="Colon segmentation", program=name, genes=genes))
    rows.append(
        dict(assay="Gut tissue", program="Injury adjustment", genes="DUOX2 DUOXA2 REG1A REG1B")
    )
    rows.append(dict(assay="Skin pairs", program="KRT adjustment", genes="KRT6A KRT6B KRT16"))
    for k in ["Defense", "Gland"]:
        rows.append(dict(assay="Gut cells", program=k, genes=E[k]))
    rows.append(dict(assay="Gut cells", program="Adhesion", genes=M["Adhesion"]))
    write(rows, "markers")
    print(x.groupby("assay")[["sections", "observations", "eligible"]].sum())


if __name__ == "__main__":
    main()
