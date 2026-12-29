"""Recompute donor-level TF models on merged subtype pseudobulks.
Run after the single-cell donor model matrix release. Preserve original eligible study designs.
"""

import sys, os, json, multiprocessing as mp
from pathlib import Path

os.umask(0o077)
OUT = Path(__file__).resolve().parent / "cellstate"
DON = OUT.parents[1] / "donors"
SRC = OUT.parents[2] / "cellular_landscape/cellstate"
sys.path[:0] = [str(SRC), str(DON.parent)]
import common, groups67 as g
import pandas as pd

common.DATA = OUT / "data"
source = SRC / "donor.py"
ns = {"__file__": str(source), "__name__": "offline"}
text = source.read_text().split("if __name__=='__main__':")[0]
# Keep original ULM and donor design. Read canonical labels supplied by the same
# model matrix builder that performs subtype pooling and donor eligibility checks.
text = text.replace("workdir=HERE/'models'", "workdir=Path(" + repr(str(OUT)) + ")/'models'")
text = (
    text[: text.index(" labels=table(HERE")] + text[text.index(" assert records.label.notna()") :]
)
exec(compile(text, str(source), "exec"), ns)
ns.update(HERE=OUT, discovery_models=DON / "models")
table = ns["table"]


def models():
    orig = table(SRC / "donor_models.tsv")
    chosen = table(DON / "models.tsv")
    chosen = chosen[chosen.cid.isin(orig.cid)].copy()
    assert chosen.key.is_unique
    # Keep the original clinical information, without regenerating or imputing metadata.
    columns = ["cid", "id", "case", "ref", "mode", "tissue", "evidence", "block", "site", "code"]
    info = orig[columns].drop_duplicates()
    m = chosen[
        [
            "id",
            "key",
            "cid",
            "cluster",
            "n_case",
            "n_ref",
            "profiles",
            "paired",
            "is_discovery",
            "label",
            "level",
            "refit",
        ]
    ].merge(info, on=["cid", "id"], how="left", validate="many_to_one")
    assert not m["ref"].isna().any() and not m.duplicated(["cid", "level", "label"]).any()
    assert m["refit"].isin(["1", "0"]).all() and m["paired"].isin(["1", "0"]).all()
    assert m.loc[m.refit == "1", "is_discovery"].eq("True").all()
    by_key = orig.set_index("key").to_dict("index")
    for r in m.to_dict("records"):
        key = r["key"]
        assert key and "/" not in key and key not in (".", "..")
        if r["refit"] == "1":
            assert r["label"] in {a["label"] for a in g.rows(int(r["id"]), "subtype")}
            continue
        prev = by_key[key]
        assert all(
            prev[c] == r[c]
            for c in ("cid", "id", "cluster", "n_case", "n_ref", "profiles", "paired")
        ), key
        dest = ns["workdir"] / (key + ".tsv")
        src = SRC / "models" / dest.name
        assert src.is_file()
        if not dest.exists():
            dest.symlink_to(src)
        assert dest.resolve() == src.resolve(), key
    return m


def run(r):
    if r["refit"] == "0":
        return len(table(ns["workdir"] / (r["key"] + ".tsv")))
    try:
        return ns["fit"](r)
    except Exception as err:
        raise RuntimeError(r["key"]) from err


if __name__ == "__main__":
    m = models()
    print("Selected models", len(m), "refits", m.refit.eq("1").sum(), flush=True)
    with mp.get_context("fork").Pool(8) as pool:
        results = pool.map(run, m.to_dict("records"))
    ns["merge"](m, results)
    d = pd.read_table(OUT / "donor_effects.tsv.gz", keep_default_na=False)
    assert not d.duplicated(["id", "cid", "level", "label", "tf"]).any()
    for col in ("p", "q", "q_all"):
        assert d[col].between(0, 1).all()
    (OUT / "donors.ready.json").write_text(
        json.dumps(
            dict(
                models=d.key.nunique(),
                refits=int(m.refit.eq("1").sum()),
                tests=len(d),
                projects=d.id.nunique(),
            ),
            indent=2,
        )
    )
