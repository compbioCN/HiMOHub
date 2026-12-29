"""Check cluster keys, denominators and donor-marker direction tables for release."""

from pathlib import Path
import pandas as pd
from ontology import HERE


def run():
    read = lambda name: pd.read_csv(HERE / name, sep="\t", keep_default_na=False)
    summary = read("annotation_qc.tsv").set_index("lineage").loc["All"]
    sub = read("subtypes.tsv").set_index("cluster")
    ev = read("evidence.tsv").set_index("cluster")
    train = read("cluster_support.tsv").set_index("cluster")
    sig = read("marker_support.tsv")
    studies = read("marker_projects.tsv.gz")
    assert sub.index.is_unique and ev.index.is_unique and train.index.is_unique
    assert (
        set(sub.index)
        == set(ev.index)
        == set(read("../clusters/levels.tsv").cluster) & set(ev.index)
    )
    fine = ev[ev.pooled_slot == 0]
    assert set(fine.index) == set(train.index)
    for lineage in ("Stellate", "Odontoblast"):
        rare = train[train.lineage == lineage]
        if len(rare):
            assert (rare.reference_scope == "all_profiles").all()
            assert (rare.landmarks == fine.loc[rare.index, "profiles"]).all()
            assert (rare.known_donors <= rare.landmarks).all()
    assert (ev.cells + ev.nuclei + ev.mode_unknown == ev.profiles).all()
    assert ev.profiles.sum() == summary.profiles
    assert set(ev[ev.lineage_review == 1].index) == set(read("lineage_review.tsv").cluster)
    assert (sub.loc[ev.lineage_review == 1].confidence == "low").all()
    assert (sig.donor_positive + sig.donor_negative <= sig.paired_donors).all()
    assert (sig.paired_donors <= sig.known_donors).all()
    assert (sig.projects_positive_ge3 <= sig.projects_ge3_donors).all()
    assert (sig.projects_ge3_donors <= sig.paired_projects).all()
    assert not studies.duplicated(["cluster", "project", "gene"]).any()
    named = sig[sig.name_marker == 1].set_index("cluster")
    assert named.index.is_unique
    assert all(fine.loc[k].marker == r.gene for k, r in named.iterrows())
    assert set(named.index) == set(fine[fine.marker != ""].index)
    print(summary.to_dict())
    print("Known donor denominator and direction checks")
    print("Reference profiles by scope", train.groupby("reference_scope").landmarks.sum().to_dict())
    print("At least 3 paired donors", (train.paired_donors >= 3).sum())
    print("At least two projects with 3 paired donors each", (train.projects_ge3_donors >= 2).sum())
    print(
        "At least 5 of the top markers higher in a majority of paired donors",
        (pd.to_numeric(train.markers_majority_positive, errors="coerce") >= 5).sum(),
    )
    named = named[named.paired_donors >= 3]
    print(
        "Display marker positive in most matched donors",
        (named.donor_positive * 2 > named.paired_donors).sum(),
        "of",
        len(named),
    )
    print("Review", list(ev[ev.lineage_review == 1].index))


if __name__ == "__main__":
    run()
