from model import *
import pandas as pd
from multiprocessing import Pool


def work(i):
    h = header(i)
    pairs = pair_results(i)
    for level in ["lineage", "subtype"]:
        summary = fetch(i, level, min_n=30)
        (D / str(i) / (level + ".json")).write_text(json.dumps(summary, allow_nan=False))
    (D / str(i) / "pairs.json").write_text(json.dumps(pairs, allow_nan=False))
    return pairs


if __name__ == "__main__":
    rows = []
    log = []
    with Pool(4) as pool:
        for i, pairs in enumerate(pool.imap(work, range(260))):
            h = header(i)
            for m in pairs:
                t, u = [h["groups"][m[k]] for k in ("a", "b")]
                lab = lambda g: " / ".join(
                    str(g[j])
                    for j in [
                        "tissue",
                        "disease",
                        "reference",
                        "modality",
                        "inflammation",
                        "treatment",
                    ]
                    if str(g[j]) != "Not reported"
                )
                for b in m["rows"]:
                    rows.append(
                        dict(
                            id=i,
                            project=h["project"],
                            group_A=lab(t),
                            group_B=lab(u),
                            left=m["a"],
                            right=m["b"],
                            **b,
                        )
                    )
            log.append(
                dict(
                    id=i,
                    project=h["project"],
                    profiles=h["profiles"],
                    linked=h["linked"],
                    donors=h["donors"],
                    strata=len(h["groups"]),
                    programs=len(s.programs(i)),
                    paired_comparisons=len(pairs),
                    tests=sum(len(x["rows"]) for x in pairs),
                )
            )
    pd.DataFrame(log).to_csv(D.parent / "studies.tsv", index=False, sep="\t")
    df = pd.DataFrame(rows)
    df["q_global"] = false_discovery_control(df.p)
    df.to_csv(D.parent / "paired_results.tsv", index=False, sep="\t")
    print(
        df.groupby("level").agg(
            tests=("p", "size"),
            within=("q", lambda x: sum(x < 0.05)),
            global_bh=("q_global", lambda x: sum(x < 0.05)),
        )
    )
    print(pd.DataFrame(log).sum(numeric_only=True))
