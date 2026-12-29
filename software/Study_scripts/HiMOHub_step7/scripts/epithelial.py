"""Patient-level fractions of marker-positive epithelial cells independent of cluster labels."""

from states import *
from score import design, regress

out = []
donors = []
hits = ["S100A8", "S100A9", "LCN2"]
fns = ["S100A8", "S100A9", "LCN2", "two_of_three", "all_three", "LCN2_and_S100"]
for f in sorted(cache.glob("Epithelial.*.sub.npz")):
    j = f.name.split(".")[1]
    k, _, d, z, _ = targets[j]
    if z["disease_id"] not in ["02.01", "02.02"]:
        continue
    panel_ix = [panel.index(g) for g in hits]
    if not all(i in np.load(cache / (j + ".npz"))["mapped"] for i in panel_ix):
        continue
    x, m, use, idx = unpack(f)
    ann = list(read(d / "cell_types.tsv"))
    pt = np.array([r["donor"] for r in ann])[m[:, 1]]
    Y = x[:, panel_ix].toarray() > 0
    y = np.column_stack([Y, Y.sum(1) >= 2, Y.sum(1) == 3, Y[:, 2] & (Y[:, 0] | Y[:, 1])])
    q = {r["donor"]: int(r["kept"]) for r in read(d / "qc.tsv")}
    a = [
        r
        for r in read(d / "pseudobulk.tsv")
        if r["lineage"] == "Epithelial"
        and int(r["cells"]) >= 20
        and int(r["umi"]) >= 10000
        and q[r["donor"]] >= 100
    ]
    if len(a) < 8:
        continue
    rates = []
    lib = []
    for r in a:
        ix = pt == r["donor"]
        assert int(ix.sum()) == int(r["cells"])
        rates.append(100 * y[ix].mean(0))
        lib.append(np.log(m[ix, 2]).mean())
        donors.append(
            dict(
                contrast=j,
                project=z["source"],
                donor=r["donor"],
                arm=r["arm"],
                cells=ix.sum(),
                log_depth=lib[-1],
                **dict(zip(fns, rates[-1])),
            )
        )
    C = design(z, a)
    paired = z["adjust"] in ["paired", "pair"]
    nc = sum(r["arm"] == "case" for r in a)
    if (paired and len(C) < 4) or min(nc, len(a) - nc) < 4:
        continue
    for add in [False, True]:
        if paired and add:
            continue
        cur = regress(np.column_stack([C, lib]) if add else C, np.array(rates), paired)
        if cur:
            for name, t0 in zip(fns, cur):
                if t0["se"] > 1e-10:
                    out.append(
                        dict(
                            contrast=j,
                            project=z["source"],
                            disease_id=z["disease_id"],
                            tissue=z["tissue"],
                            depth_adjusted=int(add),
                            rule=name,
                            n_case=len(C) if paired else nc,
                            n_reference=len(C) if paired else len(a) - nc,
                            **t0,
                        )
                    )
adjust(out)
save("states/epithelial.tsv", out)
save("states/epithelial_donors.tsv", donors)
