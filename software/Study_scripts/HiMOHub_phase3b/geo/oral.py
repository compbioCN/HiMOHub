from textcounts import *


def run(g, post=False):
    a = Data(g)
    gs = {r["sample_id"]: r for r in geos(a.pr)}
    if g == "171213":
        subset = [r for r in files(g) if "PDT" not in r["name"]]
        sep = "\t"
    else:
        subset = [r for r in files(g) if ("Post" if not post else "Ctrl") not in r["name"]]
        sep = ","
    genes = []
    for r in subset:
        x, b, gs0 = dense(r["file_id"], sep)
        assert len(set(gs0)) == len(gs0)
        genes.append(set(gs0))
    common = sorted(set.intersection(*genes))
    for row in subset:
        tag = row["file_id"]
        r = gs[row["name"].split("_")[0]]
        d = r["title"]
        c = char(r)
        if g == "171213":
            assert re.fullmatch("(PD|HC)[0-9]", d) and d in row["name"]
            v = d[:2]
            attr = dict(label=v, age=int(c["age"]), sex=c["gender"])
            assert v in c["group"]
            feature = "unsorted periodontal tissue"
        else:
            assert d in row["name"] and re.fullmatch("(Pre|Post|Ctrl)[0-9]", d)
            v = d[:-1]
            feature = "unsorted PBMC"
            if v != "Ctrl":
                assert c["time point"].lower().startswith(v.lower())
            attr = dict(label=v)
            if post:
                attr["pair"] = d[-1]
        z, b, cols = dense(tag, sep)
        lookup = {k: i for i, k in enumerate(cols)}
        data = z[:, [lookup[k] for k in common]].tocsr()
        data.sort_indices()
        retained = data.sum() / z.sum()
        assert retained > 0.98
        a.add(
            tag,
            [],
            data,
            [(k, k) for k in common],
            [d] * len(b),
            {d: attr},
            [feature] * len(b),
            {feature: "All_captured"},
            r["sample_id"],
        )
        a.lib[-1].update(
            source_features=len(cols), source_umi=int(z.sum()), fraction_retained=retained
        )
    if g == "171213":
        a.save(
            "PD_periodontium_mixed",
            "08.01",
            "severe chronic periodontitis",
            "periodontal tissue",
            "untreated vs healthy; BD Rhapsody; common genes only; mixed cells",
            "age+sex",
            "PD",
            "HC",
        )
    elif not post:
        a.save(
            "PD_PBMC_mixed",
            "08.01",
            "periodontitis",
            "PBMC",
            "pre-treatment vs healthy; mixed cells; linked to GSE244515",
            "none",
            "Pre",
            "Ctrl",
        )
    else:
        a.save(
            "PD_PBMC_pairs",
            "08.01",
            "periodontitis",
            "PBMC",
            "pre and post nominal matching; link inferred from numbered sample labels",
            "pair",
            "Post",
            "Pre",
            "descriptive",
        )


if __name__ == "__main__":
    run("171213")
    run("174609")
    run("174609", True)
