from transfer import *
from types import SimpleNamespace

markers = sorted(
    {
        g
        for k in get("pan.tsv").query("kind=='Full' and q<.05").family.tolist()
        + ["PF030", "PF060", "PF044", "PF019", "PF082"]
        for g in gs[k][:6]
    }
)


def run_marker(s):
    X, a = design(s)
    available = [g for g in markers if g in a]
    Y = a[available].values
    b, l, h, p = fit(X, Y, s.covariates == "pair", a.index)
    return pd.DataFrame(
        dict(
            kind="Gene",
            gene=available,
            project=s.project,
            idx=s.idx,
            block=s.block,
            dx=s.disease_id,
            site=s.compartment,
            size=len(X),
            case=int(s.n1),
            ref=int(s.n0),
            effect=b,
            lo=l,
            hi=h,
            p=p,
        )
    )


if __name__ == "__main__":
    with get_context("fork").Pool(4) as pool:
        r = pd.concat(
            pool.map(run_marker, [SimpleNamespace(**x) for x in plans.to_dict("records")])
        )
    r["q"] = adj(r.p)
    put(r, "genes.tsv.gz")
    z = recurrence(r, ["kind", "gene", "dx", "site"])
    put(z, "gene_recurrence.tsv")
    print(z[(z.gene.isin(gs["PF068"])) & (z.q < 0.05)].groupby("gene").size())
