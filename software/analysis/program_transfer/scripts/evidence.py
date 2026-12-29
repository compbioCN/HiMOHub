"""Read-only local JSON tool for retrieving HiMOHub program evidence without free-form SQL."""

import sqlite3, json, sys, argparse
from pathlib import Path

root = Path(__file__).resolve().parents[1]


def lookup(topic, value):
    c = sqlite3.connect((root / "program_transfer.sqlite").as_uri() + "?mode=ro", uri=True)
    c.row_factory = sqlite3.Row
    c.execute("PRAGMA query_only=ON")

    def q(sql, *p):
        return [dict(x) for x in c.execute(sql, p)]

    result = dict(
        topic=topic,
        query=value,
        release="program_transfer_20261218",
        source="program_transfer.sqlite",
        warning="Research only. No clinical thresholds, causal role or treatment prediction.",
    )
    if topic == "gene":
        result["programs"] = q(
            "SELECT * FROM top_genes WHERE gene=? COLLATE NOCASE ORDER BY position", value
        )
        result["meaning"] = "Top 30 membership only. Each score describes the gene set."
        if value.upper() == "ROBO2":
            result.update(
                sc=q("SELECT * FROM epithelium_sc_effects WHERE subtype='all'"),
                array=q("SELECT * FROM epithelium_clinical_ileal WHERE probe='probe_mean'"),
                protein=q("SELECT * FROM epithelium_serum"),
            )
        if value.upper() == "DUOX2":
            result["single_vs_panel"] = q("SELECT * FROM atlas_duox2_check")
    elif topic == "program":
        result["genes"] = q("SELECT * FROM top_genes WHERE program=? ORDER BY position", value)
        result["evidence"] = q(
            "SELECT * FROM v_effect WHERE program=? ORDER BY scope,contrast", value
        )
        result["not_scored"] = q(
            "SELECT * FROM atlas_eligibility WHERE program=? AND status!='ok'", value
        )
        result["ileum_bulk"] = q("SELECT * FROM atlas_ileum WHERE program=?", value)
        result["skin_reference"] = q("SELECT * FROM skin_reference WHERE program=?", value)
        result["skin_controlled"] = q("SELECT * FROM skin_controlled WHERE program=?", value)
        result["reference_switch"] = q("SELECT * FROM skin_reference_switch WHERE program=?", value)
        result["meaning"] = (
            "Effects are case minus reference within each model. Activity reuses cases. CD_ileum belongs to IBDverse. Array and skin scores are study-specific."
        )
    elif topic == "pair":
        result["pair"] = q("SELECT * FROM atlas_pair_recurrence WHERE pair=?", value)
        result["drop_tissue"] = q("SELECT * FROM atlas_omit_organ WHERE pair=?", value)
        result["by_study"] = q("SELECT * FROM atlas_robust_pairs WHERE pair=?", value)
        result["meaning"] = (
            "Within-donor correlation across lineages does not imply cell communication."
        )
    elif topic == "disease":
        result["sc"] = q("SELECT * FROM v_model WHERE disease_id=?", value)
        result["bulk"] = q("SELECT * FROM reference_bulk_models WHERE disease_id=?", value)
    else:
        raise ValueError("unknown lookup type")
    result["status"] = (
        "ok" if any(isinstance(v, list) and v for v in result.values()) else "no_match"
    )
    c.close()
    return result


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("topic", choices=["gene", "program", "pair", "disease"])
    arg.add_argument("value")
    a = arg.parse_args()
    print(
        json.dumps(lookup(a.topic, a.value.strip()), ensure_ascii=False, indent=2, allow_nan=False)
    )
