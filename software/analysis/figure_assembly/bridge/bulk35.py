"""Derive training backgrounds and test bulk module overlaps with the 85 atlas programs."""

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, false_discovery_control

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "root", type=Path, nargs="?", default=here.parents[1], help="Root of the working study tree"
)
parser.add_argument(
    "--archived",
    action="store_true",
    help="Use the released training backgrounds and family matching replication tests",
)
parser.add_argument(
    "--output", type=Path, default=here, help="Destination for the three result tables"
)
args = parser.parse_args()
out = args.output.resolve()
out.mkdir(parents=True, exist_ok=True)
root = args.root.resolve()
path = root / "program_discovery/evaluation"
replay = here.parents[2] / "Bulk_module_replay"
sheet = root / "figure_assembly/Submission/Supplementary_Table_2.xlsx"
if sheet.exists() and not args.archived:
    q = pd.read_excel(sheet, sheet_name="Gene support")
else:
    q = pd.read_table(replay / "programs.tsv.gz")
if args.archived:
    contexts = pd.read_table(path / "bulk/contexts.tsv", dtype=str, keep_default_na=False)
    C = {row.idx: row for row in contexts.itertuples(index=False)}
    ref = pd.read_table(replay / "background.tsv.gz", dtype={"train": str})
    pools = {k: set(g.gene) for k, g in ref.groupby("train")}
    assert len(pools) == 47 and all(len(p) == 1500 for p in pools.values())
else:
    # Importing the original loader changes the working directory to the bulk subfolder.
    sys.path.insert(0, str(path))
    from modules import load, C
gsets = {k: set(z.gene) for k, z in q.groupby("family")}
d = root / "program_families/bulk/data"
w = pd.read_table(path / "bulk/weights.tsv", dtype={"train": str})
r = pd.read_table(here / "replication_all.tsv.gz" if args.archived else d / "replication.tsv")
test = r[(r.scenario == "Full") & (r.scope == "all")].set_index("module")
stable = r[r.scope == "all"].groupby("module").q2.max()
results = []
eleg = []
assert len(test) == 442 and len(gsets) == 85
for train, v in w.groupby("train"):
    if args.archived:
        pool = pools[train]
    else:
        genes, meta, Z, D, Y, s = load(train)
        pool = set(genes[np.argsort(-s)[:1500]])
    assert set(v.gene) <= pool
    eleg.extend([(train, g) for g in sorted(pool)])
    for mid, gs in v.groupby("module"):
        core = set(gs.gene)
        lead = gs.loc[gs["rank"] == 1, "gene"].item()
        t = test.loc[mid]
        for label, pg in gsets.items():
            target = pg & pool
            hits = target & core
            drop = hits - {lead}
            results.append(
                [
                    train,
                    C[train].disease,
                    C[train].tissue,
                    C[train].project,
                    mid,
                    t.discovery,
                    t.n,
                    t.q2,
                    stable[mid],
                    label,
                    len(pool),
                    len(core),
                    len(pg),
                    len(target),
                    len(hits),
                    ";".join(sorted(hits)),
                    lead,
                    len(drop),
                    len(target - {lead}),
                ]
            )
b = pd.DataFrame(
    results,
    columns="idx disease tissue training_project bulk_module training_effect held_out replication_q max_q_seven_scoring_schemes atlas_program N K program_size eligible_genes shared genes top_gene shared_minus_top eligible_minus_top".split(),
)
assert len(b) == 442 * 85
for label, offset, m, n in [
    ("all", 0, "eligible_genes", "shared"),
    ("drop", 1, "eligible_minus_top", "shared_minus_top"),
]:
    b["p_" + label] = hypergeom.sf(b[n] - 1, b.N - offset, b[m], b.K - offset)
    b["q_" + label] = false_discovery_control(b["p_" + label].fillna(1))
b["retained"] = (b.q_all < 0.05) & (b.replication_q < 0.05)
b["robust"] = b.retained & (b.q_drop < 0.05) & (b.max_q_seven_scoring_schemes < 0.05)
if args.archived:
    assert ((b.q_all < 0.05).sum(), b.retained.sum(), b.robust.sum()) == (135, 11, 8)
b.sort_values(["q_all", "bulk_module"]).to_csv(out / "All_pairs.tsv.gz", index=False, sep="\t")
b[b.retained].sort_values("q_all").to_csv(out / "Overlaps.tsv", index=False, sep="\t")
pd.DataFrame(eleg, columns=["train", "gene"]).to_csv(
    out / "Background.tsv.gz", sep="\t", index=False
)
for sub in [b[b.q_all < 0.05], b[b.retained], b[b.robust]]:
    print(
        len(sub),
        sub.bulk_module.nunique(),
        sub.atlas_program.nunique(),
        sub.disease.nunique(),
        sub.tissue.nunique(),
    )
    print(sub.groupby("atlas_program").disease.nunique().nlargest(6))
