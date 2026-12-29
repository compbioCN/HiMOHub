"""Define matched regional comparisons. Each model has one unit per study patient label."""

from cc import *

a = np.load("renal.npz")
n = a["n"]
x = a["x"]
genes = list(a["gene"])
cells = list(a["cell"])
units = list(a["unit"])
regions = list(a["region"])
tab = {r["unit"]: r for r in read(K / "renal_units.tsv")}
amb = {r["unit"] for r in read(K / "renal_key_qc.tsv") if int(r["participant_labels"]) > 1}
disease = {"SLE": "07.02", "ANCA": "01.12", "GBM": "07.03"}
levels = {k: [j] for j, k in enumerate(cells[:-1])}
levels["MAC_and_Mono"] = [cells.index("MAC"), cells.index("Mono")]
levels["All_assigned"] = list(range(len(cells) - 1))


def sets():
    for run in ["batch0", "unambiguous", "prob80", "all_batches"]:
        m = int(run == "prob80")
        for cond, dx in disease.items():
            ix = np.array(
                [
                    i
                    for i, u in enumerate(units)
                    if tab[u]["group"] in (cond, "Cntrl")
                    and (run == "all_batches" or tab[u]["batch"] == "0")
                    and (run != "unambiguous" or u not in amb)
                ]
            )
            case = np.array([int(tab[units[i]]["group"] == cond) for i in ix])
            yield run, m, dx, cond, ix, case


def welch(z, g):
    a = z[g == 1]
    b = z[g == 0]
    k = len(a)
    l = len(b)
    if min(k, l) < 3:
        return {}
    ua = a.var(ddof=1) / k
    ub = b.var(ddof=1) / l
    if ua + ub < 1e-15:
        return {}
    eff = a.mean() - b.mean()
    df = (ua + ub) ** 2 / (ua**2 / (k - 1) + ub**2 / (l - 1))
    se = np.sqrt(ua + ub)
    rad = t.ppf(0.975, df) * se
    return dict(
        effect=eff,
        lo=eff - rad,
        hi=eff + rad,
        p=2 * t.sf(abs(eff / se), df),
        mean1=a.mean(),
        mean0=b.mean(),
    )


if __name__ == "__main__":
    # Genomic counts by eligible unit × cell type × region and archived input scope.
    rows = []
    design = []
    comp = []
    for run, m, dx, cond, ix, case in sets():
        den = n[m, ix, :, :-1].sum(-1)
        for cell, ixc in levels.items():
            col = n[m, ix][:, :, ixc].sum(2)
            yy = x[m, ix][:, :, ixc, :].sum(2)
            ok = (col >= 20) & (yy.sum(2) >= 1000)
            for stat, zones in [
                ("glomerular", [1]),
                ("periglomerular", [2]),
                ("other", [0]),
                ("glom_minus_peri", [1, 2]),
            ]:
                meta = dict(run=run, disease_id=dx, case=cond, cell=cell, region=stat)
                inc = ok[:, zones].all(1)
                k, l = map(int, np.bincount(case[inc], minlength=2))
                mid = len(design) + 1
                design.append(dict(id=mid, **meta, n1=l, n0=k, enough=int(min(k, l) >= 3)))
                if min(k, l) >= 3:
                    for j in np.flatnonzero(inc):
                        for h in zones:
                            rows.append(
                                dict(
                                    id=mid,
                                    unit=units[ix[j]],
                                    case_indicator=int(case[j]),
                                    glom=int(h == 1),
                                    ncell=col[j, h],
                                    counts=yy[j, h],
                                )
                            )
                if cell == "All_assigned":
                    continue
                take = (den[:, zones] >= 50).all(1)
                pr = col[take][:, zones] * 100.0 / den[take][:, zones]
                y = pr[:, 0] if len(zones) == 1 else pr[:, 0] - pr[:, 1]
                g = case[take]
                est = welch(y, g)
                comp.append(
                    dict(
                        **meta,
                        n1=g.sum(),
                        n0=len(g) - g.sum(),
                        **{
                            k: est.get(k, "") for k in ("mean1", "mean0", "effect", "lo", "hi", "p")
                        },
                    )
                )
    for run in sorted(set(q["run"] for q in comp)):
        adjust([r for r in comp if r["run"] == run])
    write("renal_composition.tsv", comp)
    write("renal_design.tsv", design)
    with gzip.open("renal_matrix.tsv.gz", "wt") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["id", "unit", "case_indicator", "glom", "ncell", *genes])
        for r in rows:
            w.writerow(
                [r["id"], r["unit"], r["case_indicator"], r["glom"], r["ncell"], *r["counts"]]
            )
    print(len(design), sum(r["enough"] for r in design), len(rows), len(comp))
