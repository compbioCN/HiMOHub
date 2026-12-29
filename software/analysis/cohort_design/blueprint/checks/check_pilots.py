"""Recount two exploratory signals. Inputs are read-only, outputs contain no donor or sample IDs.

Run with python3 -B check_pilots.py in the project workspace.
Inputs require pandas, NumPy, SciPy and the local files referenced below.
"""

from contextlib import closing
from pathlib import Path
import sqlite3
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
FINAL = ROOT / "study_harmonization"


def save(df, name):
    df.to_csv(HERE / name, sep="\t", index=False, float_format="%.10g")


def gingiva():
    # Periodontitis vs healthy. The two methylation scales are kept separate.
    folder = ROOT / "assay_comparisons/methyl/models"
    panels = []
    for acc, scale in [("GSE173081", "signal"), ("GSE267170", "beta")]:
        x = pd.read_csv(
            folder / f"{acc}_GPL21145.tsv.gz", sep="\t", usecols=["probe", "effect", "p"]
        )
        assert not x.isna().any().any() and x.p.between(0, 1).all()
        panels.append(x.rename(columns={"effect": f"{acc}_{scale}", "p": f"p_{acc}"}))
    both = panels[0].merge(panels[1], on="probe", validate="1:1")
    agree = both.GSE173081_signal * both.GSE267170_beta > 0
    both["joint_p"] = np.where(agree, np.maximum(both.p_GSE173081, both.p_GSE267170), 1.0)
    both["joint_q"] = false_discovery_control(both.joint_p)
    old = pd.read_csv(FINAL / "methyl/gingiva.tsv", sep="\t")
    # Comparison 235 uses the same 36 gingiva specimens in GSE173081 and GSE173078.
    # The upstream partial r adjusts for group, age, sex, and batch.
    with closing(
        sqlite3.connect((FINAL / "HiMOHub_atlas.sqlite").as_uri() + "?mode=ro", uri=True)
    ) as c:
        assert c.execute(
            "SELECT project, modality, n1 FROM comparison WHERE id=235"
        ).fetchone() == ("GEO/GSE173081", "CpG_RNA", 36)
        paired = pd.read_sql_query(
            """SELECT feature AS probe, gene, effect AS partial_r,
                                fdr AS paired_rna_q FROM measurement WHERE id=235""",
            c,
        )
    assert paired.probe.is_unique and len(paired) == 129512
    # The two cutoffs overlap in one source. Their intersection is a shortlist,
    # not a third independent replication or a new combined FDR.
    hits = both.loc[both.joint_q < 0.05]
    selected = hits.merge(paired[paired.paired_rna_q < 0.05], on="probe", validate="1:1")
    assert (len(both), len(hits), len(selected), selected.gene.nunique()) == (342119, 2771, 28, 26)
    assert len(old) == 1222 and sum(old.bh < 0.05) == 51
    summary = pd.DataFrame(
        [
            ("original_panel_shared_probes", len(old)),
            ("original_panel_same_direction_BH05", int((old.bh < 0.05).sum())),
            ("all_shared_probes_in_processed_autosomal_sets", len(both)),
            ("same_direction_BH05", len(hits)),
            ("paired_specimens_GSE173081_GSE173078", 36),
            ("paired_RNA_CpG_partial_correlations", len(paired)),
            ("paired_RNA_CpG_BH05", int((paired.paired_rna_q < 0.05).sum())),
            ("intersection_probes", len(selected)),
            ("intersection_genes", selected.gene.nunique()),
        ],
        columns=["measure", "count"],
    )
    save(summary, "gingiva_summary.tsv")
    save(selected.sort_values(["paired_rna_q", "probe"]), "gingiva_candidates.tsv")
    print(summary.to_string(index=False))


def skin():
    # SK1 from a bulk skin training set. Only the original active arm has paired
    # late follow-up. Compare markers in the same people at weeks 12 and 52.
    source = ROOT / "cohort_inventory/therapy"
    visits = {"GSE201827_Secukinumab_84": "week12", "GSE201827_Secukinumab_364": "week52"}
    samples = pd.read_csv(source / "series_pairs.tsv", sep="\t")
    scores = pd.read_csv(source / "recovery_scores.tsv.gz", sep="\t")
    a = samples[samples.series.isin(visits)].copy()
    b = scores[scores.series.isin(visits) & scores.program.eq("SK1")].copy()
    assert not a.isna().any().any() and not b[["L0", "N0", "Lt", "Nt"]].isna().any().any()
    d = a.merge(b, on=["series", "pair"], validate="1:1", suffixes=("_id", "_score"))
    assert len(d) == len(a) == len(b)
    d["visit"] = d.series.map(visits)
    d["switch"] = (d.Lt_score <= d.N0_score) & (d.Lt_score > d.Nt_score)
    assert not d.duplicated(["visit", "L0_id", "N0_id"]).any()
    # Check baseline lesion and nonlesion pairs agree in their identifiers and scores.
    baseline = ["L0_id", "N0_id"]
    assert (d.groupby(baseline)[["pair", "L0_score", "N0_score"]].nunique() == 1).all().all()
    x = d.pivot(index=baseline, columns="visit", values="switch").dropna()
    transition = pd.crosstab(x.week12, x.week52).reindex(
        index=[False, True], columns=[False, True], fill_value=0
    )
    assert transition.to_numpy().tolist() == [[6, 4], [9, 8]]
    assert len(x) == 27
    rows = []
    for visit in visits.values():
        sub = d[d.visit.eq(visit)]
        assert sub.pair.is_unique
        rows.append(["available_at_visit", visit, len(sub), int(sub.switch.sum())])
        rows.append(["both_visits", visit, len(x), int(x[visit].sum())])
    summary = pd.DataFrame(
        rows, columns=["population", "visit", "participants", "Lt_le_N0_and_Lt_gt_Nt"]
    )
    result = pd.DataFrame(
        [(int(i), int(j), int(transition.at[i, j])) for i in [False, True] for j in [False, True]],
        columns=["switch_week12", "switch_week52", "participants"],
    )
    save(summary, "skin_summary.tsv")
    save(result, "skin_transition.tsv")
    print(summary.to_string(index=False))
    print(result.to_string(index=False))


if __name__ == "__main__":
    gingiva()
    skin()
