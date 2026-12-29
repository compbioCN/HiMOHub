"""Freeze direction in IBDome. Score case and placebo biopsies on baseline scales."""

from context import *
from skin import comp
import subprocess, io

D = top / "cohort_inventory/therapy"
members = read(D / "members.tsv")
genes = read(data / "conditional_genes.tsv").set_index("program").included.str.split("|").to_dict()
joint = read(data / "conditional_meta_main.tsv").query("q<0.05")
sgn = dict(zip(joint.program, np.sign(joint.beta)))
assert len(sgn) == 4


def matrix(dx):
    g0 = sorted(set(sum([genes[k] for k in sgn], [])))
    if dx == "UC":
        expr = (
            """o=readRDS('../../discovery_cohort/results/UC_tx/normalized.rds')
        y=o$expression[o$feature %in% c("""
            + ",".join("'" + g + "'" for g in g0)
            + """),,drop=FALSE]
        colnames(y)=o$samples$sample_id
        rownames(y)=o$feature[o$feature %in% c("""
            + ",".join("'" + g + "'" for g in g0)
            + """)]
        write.table(y,file='',sep='\t',quote=FALSE,col.names=NA)"""
        )
        return pd.read_csv(
            io.StringIO(
                subprocess.check_output(["Rscript", "--vanilla", "-e", expr], text=True, cwd=here)
            ),
            index_col=0,
            sep="\t",
        ).T
    src0 = read(D / "staged.tsv").query('project=="GEO/GSE112366"').iloc[0].source
    probe = pd.read_csv(
        top / "study_harmonization/bulk/array_map.tsv.gz", sep="\t", dtype=str
    ).query('platform=="GPL13158"')
    mp = probe[probe.symbol.isin(g0)].set_index("feature").symbol
    import gzip

    with gzip.open(src0, "rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
        X = pd.read_csv(f, sep="\t", dtype={"ID_REF": str}, comment="!").set_index("ID_REF")
    vals = X.loc[X.index.isin(mp.index)]
    return vals.groupby(mp.reindex(vals.index)).median().T


def run():
    pts = []
    cov = []
    stats = []
    for dx, active, placebo in [("UC", "A16", "A15"), ("CD", "A258", "A259")]:
        X = matrix(dx)
        G = members[members.model.isin([active, placebo])]
        z = G.pivot(index=["model", "pair", "response"], columns="arm", values="sid").reset_index()
        assert (
            z["control"].isin(X.index).all() and z["case"].isin(X.index).all() and G.sid.is_unique
        )
        B = X.loc[z.control]
        X = (X - B.mean()) / B.std()
        assert X.notna().all().all()
        scores = {}
        for key in sgn:
            subset = [g for g in genes[key] if g in X]
            cov.append([dx, key, len(subset), len(genes[key]), "|".join(subset)])
            q = X[subset].mean(1)
            scores[key] = (q - q.loc[z.control].mean()) / q.loc[z.control].std()
        score = sum(scores[k] * w for k, w in sgn.items())
        scores["Joint"] = (score - score.loc[z.control].mean()) / score.loc[z.control].std()
        assert sum(a / b for d, k, a, b, _ in cov if d == dx) >= 3
        for k, sc in scores.items():
            if k != "Joint" and len(set(genes[k]) & set(X)) < 0.8 * len(genes[k]):
                continue
            g = pd.DataFrame(
                dict(
                    dx=dx,
                    program=k,
                    arm=np.where(z.model == active, "Active", "Placebo"),
                    respond=z.response.isin(["Y", "responder"]),
                    initial=z.control.map(sc),
                    follow=z.case.map(sc),
                )
            )
            g["change"] = g.follow - g.initial
            pts.append(g)
            t = g[g.arm == "Active"]
            c = g[g.arm == "Placebo"]
            for which, y, v in [
                ("active", t.change, None),
                ("placebo", c.change, None),
                ("treated_minus_placebo", t.change, c.change),
                ("response_change", t[t.respond].change, t[~t.respond].change),
                ("response_initial", t[t.respond].initial, t[~t.respond].initial),
            ]:
                stats.append([dx, k, which, len(y), 0 if v is None else len(v), *comp(y, v)])
    save(pd.DataFrame(cov, columns="dx program measured total genes".split()), "gut_tx_genes")
    save(pd.concat(pts), "gut_tx_points")
    tt = pd.DataFrame(stats, columns="dx program test n1 n0 effect lo hi p".split())
    tt["q"] = fdr(tt.p)
    save(tt, "gut_tx_tests")
    print(tt.query("q<.05 or program=='Joint'").round(4).to_string())


if __name__ == "__main__":
    run()
