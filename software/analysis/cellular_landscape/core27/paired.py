from visits import setup, codes
from genes import targets, pair
from atlas import *
from comparison import adjust


def make():
    rows = []
    pools = {}
    ct = []
    top = []
    sets = {s: gs.split("|") for s, gs in zip(names, fam.genes)}
    sets.update(
        {
            k: targets[k]
            for k in [
                "S100A8 + S100A9",
                "Epithelial stress reduced",
                "S100 response reduced",
                "S100A8",
                "S100A9",
            ]
        }
    )
    sets["Defense"] = ["S100A7", "S100A8", "S100A9", "PI3", "LCN2", "SERPINB3", "SERPINB4"]
    for c in codes:
        for info, x, tech in setup(c):
            study, organ, design, key = info
            if design != "Paired":
                continue
            idx = ["donor", "site", "visit"]
            g = x.groupby(idx)
            x["lineage"] = x.cluster.map(cat.lineage)
            avail = {k: [s for s in v if x[s].notna().all()] for k, v in sets.items()}
            gg = {k: v for k, v in avail.items() if len(v) >= 0.8 * len(sets[k])}
            ct.extend(
                [study, key, k, len(sets[k]), len(v), "|".join(v), k in gg]
                for k, v in avail.items()
            )
            p = pd.DataFrame({k: x[v].sum(axis=1) for k, v in gg.items()})
            data = pd.concat([x[idx + ["cluster", "lineage", "profiles"]], p], axis=1)
            base = data.groupby(idx).profiles.sum()
            people = base.index.get_level_values(0).nunique()
            scores = list(gg)

            def stats_for(t):
                a, b = [t.xs(i, level="visit").groupby(level="donor").mean() for i in [0, 1]]
                assert a.index.equals(b.index) and len(a) == people
                z = b - a
                est = stats.ttest_1samp(z, 0, axis=0)
                lo, hi = est.confidence_interval()
                return pd.DataFrame(
                    dict(
                        study=study,
                        organ=organ,
                        context=key,
                        people=people,
                        sites=len(base) // 2,
                        program=scores,
                        before=a.mean().values,
                        after=b.mean().values,
                        beta=z.mean().values,
                        lo=lo,
                        hi=hi,
                        p=np.where(z.std() < 1e-10, 1, est.pvalue),
                    )
                )

            full = data.groupby(idx)[scores].sum().div(base, axis=0)
            all_sources = {"All": full}
            groups = [
                "Epithelial",
                "MonoMac",
                "Fibroblast",
                "Neutrophil",
                "T",
                "Endothelial",
                "Plasma",
            ]
            for ln in groups:
                ss = (
                    data[data.lineage == ln]
                    .groupby(idx)[scores]
                    .sum()
                    .reindex(base.index, fill_value=0)
                )
                all_sources[ln] = ss.div(base, axis=0)
            all_sources["Other"] = full - sum(all_sources[k] for k in groups)
            all_sources["Epithelial minus MonoMac"] = (
                all_sources["Epithelial"] - all_sources["MonoMac"]
            )
            for ln, table in all_sources.items():
                u = stats_for(table)
                u["lineage"] = ln
                rows.append(u)
            pools[key] = all_sources
            for k in list(gg):
                active = (
                    data.groupby(idx + ["cluster"])[k].sum().unstack(fill_value=0).div(base, axis=0)
                )
                v = [
                    active.xs(i, level="visit").groupby(level="donor").mean().mean() for i in [0, 1]
                ]
                for i in [0, 1]:
                    values = v[i]
                    if values.sum() <= 0:
                        continue
                    for j, s in enumerate(values.nlargest(3).index):
                        top.append(
                            [
                                study,
                                key,
                                people,
                                k,
                                "Baseline" if not i else "Follow-up",
                                j + 1,
                                s,
                                cat.loc[s, "name"],
                                values[s],
                                values[s] / values.sum(),
                            ]
                        )
            print(key, len(gg), people, flush=True)
    p = pd.concat(rows, ignore_index=True)
    p["family"] = np.where(p.program.isin(names), "85 programs", "Component panels")
    p["test"] = np.select(
        [p.lineage == "All", p.lineage == "Epithelial minus MonoMac"],
        ["Total", "Difference"],
        default="Lineages",
    )
    p = adjust(p, ["family", "test"])
    p["q_context"] = p.groupby(["family", "test", "context"]).p.transform(
        stats.false_discovery_control
    )
    save(p, "paired")
    save(
        pd.DataFrame(ct, columns="study context program expected measured genes included".split()),
        "coverage",
    )
    save(
        pd.DataFrame(
            top, columns="study context people program visit rank cluster name CP10k share".split()
        ),
        "leaders",
    )
    pd.to_pickle(pools, P / "visits.pkl")
    print(
        p.query('lineage=="All" and q<.05')
        .sort_values("q")
        .iloc[:17, [2, 3, 5, 6, 7, 8, -2]]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    make()
