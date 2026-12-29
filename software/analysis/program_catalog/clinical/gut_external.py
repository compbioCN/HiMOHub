"""External IBD gut mucosa tests of the IBDome four-score contrast."""

from context import *

d = top / "program_discovery/evaluation/bulk"
import os

cwd = os.getcwd()
sys.path.insert(0, str(d.parent))
import modules as m

os.chdir(cwd)


def mload(idx):
    os.chdir(d)
    try:
        genes, meta, Z, X, _, std = m.load(idx)
    finally:
        os.chdir(cwd)
    return pd.DataFrame(Z, columns=genes), X


def contrast(a, b):
    expr = []
    ctls = []
    for i in [a, b]:
        samples = open(d / f"expr/{i}.samples").read().splitlines()
        genes = open(d / f"expr/{i}.genes").read().splitlines()
        df = pd.DataFrame(
            np.fromfile(d / f"expr/{i}.f32", dtype="<f4").reshape(len(samples), len(genes)),
            index=samples,
            columns=genes,
            dtype=float,
        )
        arm = pd.Series({r["sample"]: r["arm"] for r in m.U[i]})
        expr.append(df.loc[arm[arm == "case"].index])
        ctls.append(df.loc[arm[arm == "control"].index].sort_index())
    assert ctls[0].equals(ctls[1])
    both = pd.concat(expr)
    assert both.index.is_unique and both.notna().all().all()
    Z = both.loc[:, both.std() > 1e-6]
    Z = (Z - Z.mean()) / Z.std()
    return Z.reset_index(drop=True), np.column_stack(
        (np.ones(len(Z)), both.index.isin(expr[0].index).astype(int))
    )


def external():
    genes = (
        read(data / "conditional_genes.tsv").set_index("program").included.str.split("|").to_dict()
    )
    joint = read(data / "conditional_meta_main.tsv").query("q<0.05")
    assert len(joint) == 4
    sgn = dict(zip(joint.program, np.sign(joint.beta)))
    print(sgn)
    allsets = {**{k: genes[k] for k in sgn}, **{k: gene_sets[k] for k in immune}}
    inp = read(d / "contexts.tsv")
    rows = []
    calls = []
    pts = []
    for r in inp[
        inp.disease_id.isin([2.01, 2.02])
        & inp.compartment.isin(["Intestine_unspecified", "Colon", "Rectum", "Ileum"])
    ].itertuples():
        idx = str(r.idx)
        for target in ["case", "active"]:
            if target == "active" and idx not in ["99", "102"]:
                continue
            Z, X = mload(idx) if target == "case" else contrast(idx, str(int(idx) + 1))
            dx = "CD" if r.disease_id == 2.01 else "UC"
            pair = r.covariates == "pair"
            comp = pd.DataFrame(index=Z.index)
            av = {}
            for k, gs in allsets.items():
                include = [g for g in gs if g in Z]
                av[k] = len(include) / len(gs)
                calls.append(
                    [r.project, idx, target, k, len(include), len(gs), av[k], "|".join(include)]
                )
                if av[k] >= 0.5:
                    comp[k] = ss.zscore(Z[include].mean(1))
            if all(k in comp for k in sgn) and sum(av[k] for k in sgn) >= 3:
                comp["Joint"] = ss.zscore(sum(comp[k] * w for k, w in sgn.items()) / 4)
            for key in list(sgn) + ["Joint"]:
                if key not in comp or av.get(key, 1) < 0.8:
                    continue
                y = comp[key].values
                for model in ["base", "immune"]:
                    if model == "base":
                        xx = X
                        b = m.effect(y, X, pair)
                    else:
                        if not all(k in comp and av[k] >= 0.5 for k in immune) or not all(
                            k in Z for k in proxy
                        ):
                            continue
                        xx = np.column_stack((X, comp[immune], Z[proxy]))
                        if len(xx) - xx.shape[1] < 10 or np.linalg.matrix_rank(xx) < xx.shape[1]:
                            continue
                        b = m.effect(y, xx, False)
                    n1 = int(X[:, 1].sum())
                    rows.append(
                        [
                            target,
                            dx,
                            idx,
                            r.project,
                            r.block,
                            r.compartment,
                            n1,
                            len(y) - n1,
                            key,
                            model,
                            b["effect"],
                            b["se"],
                            b["lo"],
                            b["hi"],
                            b["p"],
                        ]
                    )
                if target == "active":
                    pts.extend([[idx, dx, key, int(arm), z] for arm, z in zip(X[:, 1], y)])
    save(
        pd.DataFrame(
            calls, columns="project idx target program measured total coverage genes".split()
        ),
        "external_genes",
    )
    save(pd.DataFrame(pts, columns="idx dx program active z".split()), "external_activity")
    fits = pd.DataFrame(
        rows,
        columns="target dx idx project block tissue cases reference program model beta se lo hi p".split(),
    )
    fits["n"] = fits.cases + fits.reference
    # Keep all contrasts, but one per block enters the summary, preventing shared controls.
    fits = fits.sort_values(["n", "idx"], ascending=[False, True])
    fits["used"] = ~fits.duplicated(["target", "block", "program", "model"])
    fits["q"] = fits.groupby("target").p.transform(fdr)
    save(fits, "external_effects")
    summ = []
    for (prog, model), sub in fits.query('target=="case" and used').groupby(["program", "model"]):
        n = len(sub)
        if n < 3:
            continue
        v = ss.ttest_1samp(sub.beta, 0)
        summ.append(
            [
                prog,
                model,
                n,
                sub.beta.mean(),
                *v.confidence_interval(),
                v.pvalue,
                sub.cases.sum(),
                sub.reference.sum(),
            ]
        )
    meta = pd.DataFrame(summ, columns="program model sources mean lo hi p cases reference".split())
    meta["q"] = fdr(meta.p)
    save(meta, "external_meta")
    print(meta.round(4).to_string())
    print(
        fits.query('target=="active"')
        .drop(columns=["project", "block", "used"])
        .round(4)
        .to_string()
    )
    print(
        fits.query('program=="Joint" and model=="immune" and used and target=="case"')
        .drop(columns=["block"])
        .round(3)
        .to_string()
    )


if __name__ == "__main__":
    external()
