"""Local aggregate evidence lookup. Every value is bound, including pagination."""

import argparse, json, math, sqlite3
from pathlib import Path

DB = Path(__file__).resolve().parents[1] / "cohort_inventory.sqlite"
TOPICS = ("subprogram", "gene", "program", "state", "disease", "project", "lineage")


def lookup(topic, value, limit=10, offset=0):
    if (
        topic not in TOPICS
        or not isinstance(value, str)
        or not value.strip()
        or not 1 <= limit <= 100
        or offset < 0
    ):
        raise ValueError("Invalid query")
    value = value.strip()
    db = sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True)
    try:
        db.row_factory = sqlite3.Row
        db.execute("PRAGMA query_only=ON")
        active = {
            x[0]
            for x in db.execute('SELECT name FROM sqlite_master WHERE type IN ("table","view")')
        }
        result = {}
        missing = []

        def add(table, condition=None, cols="*", order="", group="", alias=None):
            if table not in active:
                missing.append(table)
                return
            query = f'SELECT {cols} FROM "{table}" WHERE {condition or topic + "=?"} ' + group
            n = db.execute("SELECT COUNT(*) FROM (" + query + ")", (value,)).fetchone()[0]
            rows = db.execute(
                query + " ORDER BY " + (order or "rowid") + " LIMIT ? OFFSET ?",
                (value, limit, offset),
            )
            result[alias or table] = dict(
                total=n,
                rows=[
                    {
                        k: (None if isinstance(v, float) and not math.isfinite(v) else v)
                        for k, v in dict(row).items()
                    }
                    for row in rows
                ],
            )

        if topic == "gene":
            for table in ("atlas_weights", "states_markers", "multi_colocalized"):
                add(
                    table,
                    "gene=? COLLATE NOCASE",
                    order="h4 DESC,rowid" if table.startswith("multi") else "position,rowid",
                )
            add("states_subprograms", "instr('|'||upper(top30)||'|','|'||upper(?)||'|')>0")
        if topic == "subprogram":
            add("states_subprograms")
            add("states_submembers")
            add("states_subeffects", order="q,rowid")
        if topic in ("lineage", "program"):
            add("atlas_programs")
        if topic in ("lineage", "state"):
            add("states_states")
        if topic == "program":
            add("atlas_weights", order="position")
            add("multi_summary")
            add("multi_projection")
        if topic == "state":
            add("states_subprograms")
            add("states_markers", order="position")
            add(
                "states_composition",
                cols="contrast,arm,SUM(cells) cells,COUNT(DISTINCT CASE WHEN cells>0 THEN donor END) donors_observed",
                group="GROUP BY contrast,arm",
                order="contrast,arm",
                alias="state_observations",
            )
        if topic in ("program", "state", "disease", "project"):
            key = "disease_id" if topic == "disease" else topic
            for t in (
                "atlas_effects",
                "multi_spatial_effects",
                "therapy_effects",
                "therapy_mp_effects",
                "therapy_mp_controlled",
                "therapy_controlled",
                "therapy_mp_reference_switch",
                "therapy_reference_switch",
                "states_proportions",
                "states_rates",
                "states_decomposition",
                "states_subeffects",
                "states_epithelial",
            ):
                if t in active and key in {r[1] for r in db.execute(f'PRAGMA table_info("{t}")')}:
                    add(t, key + "=?")
                elif t not in active and t.startswith("states"):
                    missing.append(t)
        if topic in ("disease", "project"):
            add(
                "matrix_sources",
                ("disease_id" if topic == "disease" else "project") + "=?",
                cols="dataset,contrast,layer,project,disease_id,tissue,adjust,profiles,symbols,cells,description_only",
            )
        if topic == "disease":
            add("inventory_diseases", "disease_id=?")
            add("inventory_projects_dx", "disease_id=?")
        if topic == "project":
            add("atlas_coverage")
            add("atlas_technical_files")
            add("cells_shards")
            add(
                "inventory_projects",
                cols="project,source,scope,registered,modeled,descriptive,level,n_files,n_mtx,n_h5ad,n_libraries,n_models,n_desc,model_obs,supplemental_obs,prior_status,reason",
            )
            add("inventory_projects_dx")
            add(
                "v_shards",
                "accession=?",
                "file_id,link_count,level,format,input_barcodes,retained,mapped,path,sha256",
                "file_id",
            )
            if "expanded_cells_file_projects" in active:
                add(
                    "classify_labels",
                    "file_id IN (SELECT file_id FROM expanded_cells_file_projects WHERE project=?)",
                    "lineage,SUM(cells) cells",
                    "cells DESC,lineage",
                    "GROUP BY lineage",
                    "technical_labels",
                )
        status = (
            "ok"
            if any(r["total"] for r in result.values())
            else ("unavailable" if not result else "no_match")
        )
        return dict(
            topic=topic,
            query=value,
            status=status,
            limit=limit,
            offset=offset,
            tables=result,
            unavailable=missing,
            notes="Interpret each result by source block and comparison. Library projections describe barcodes. See METHODS.md.",
        )
    finally:
        db.close()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("topic", choices=TOPICS)
    p.add_argument("value")
    p.add_argument("--limit", type=int, default=10)
    p.add_argument("--offset", type=int, default=0)
    try:
        print(
            json.dumps(
                lookup(**vars(p.parse_args())), ensure_ascii=False, indent=2, allow_nan=False
            )
        )
    except ValueError as e:
        p.error(str(e))
