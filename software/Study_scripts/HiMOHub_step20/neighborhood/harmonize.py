"""Compare shared modules with identical measured genes. Separate test families."""

import seg, grid
from test import *


def shared():
    P.update(
        C1Q="C1QB C1QC",
        IFN="OAS3 ICAM1",
        ECM="COL1A1 COL3A1 LUM",
        Remodel="MMP1 MMP9",
        Mono="CD14 LYZ S100A9",
    )
    for key in ["IFN", "C1Q", "ECM", "Mono", "Remodel"]:
        grid.G[key] = P[key]
    grid.GG = grid.M | grid.G
    grid.g = sum([x.split() for x in grid.GG.values()], [])
    seg.S = [["S100", "Mono", "C1Q", "CXCL"], [], [], ["ECM", "IFN", "Early", "Remodel"]]
    save(
        pd.DataFrame(
            [[k, x] for k, z in grid.GG.items() for x in z.split()], columns=["module", "gene"]
        ),
        "Shared_targets",
    )
    alt = I / "same"
    alt.mkdir(exist_ok=True)
    seg.I = grid.I = alt
    for f in [I / "renal.npy", *I.glob("count*.npy")]:
        if not (alt / f.name).exists():
            (alt / f.name).symlink_to(f)
    grid.analyze()
    seg.analysis()


def pool():
    a = dis(read("same/couple"))
    a = a[a.ring == "Local"].rename(columns={"organ": "src", "unit": "donor"})
    b = read("same/grid")
    b = b[b.group.isin(["lesion", "disease"]) & b.ring.eq("First")]
    b = b.groupby(["src", "donor", "state", "program"]).fisher.mean().reset_index()
    p = pd.concat([a, b])
    p = p[p.state != "Mono"] if "Mono" not in set(b.state) else p
    x = test(p, ["src", "state", "program"], "fisher", "Shared", True)
    m = p.groupby(["src", "state", "program"]).fisher.mean().reset_index()
    m = m[
        m.set_index(["state", "program"]).index.isin(
            m.groupby(["state", "program"]).size().loc[lambda x: x == 7].index
        )
    ]
    y = test(m, ["state", "program"], "fisher", "Shared_mean", True)
    print(y.sort_values("q").head(20).round(5))
    print(x[x.state.isin(["S100", "Mono"]) & x.program.eq("ECM")].round(5))
    a = p.pivot(index=["src", "donor", "state"], columns="program", values="fisher").reset_index()
    # Contrast with less matched targets
    d = []
    for i, k in enumerate(["IFN", "ECM", "Early", "Remodel"]):
        for v in ["IFN", "ECM", "Early", "Remodel"][:i]:
            d.append(a.assign(contrast=f"{k} vs {v}", delta=a[k] - a[v]).dropna(subset=["delta"]))
    d = pd.concat(d).groupby(["src", "state", "contrast"]).delta.mean().reset_index()
    d = d[
        d.set_index(["state", "contrast"]).index.isin(
            d.groupby(["state", "contrast"]).size().loc[lambda x: x == 7].index
        )
    ]
    y = test(d, ["state", "contrast"], "delta", "Shared_contrast")
    print(y.sort_values("q").head(8))


if __name__ == "__main__":
    shared()
    pool()
