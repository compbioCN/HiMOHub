"""Local evidence tools. Read-only, no execution of free text or user-provided SQL."""

import argparse, hashlib, json, sqlite3, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "HiMOHub_atlas.sqlite"
if __package__:
    from .routes import routes
else:
    from routes import routes
FIELDS = {
    "feature",
    "program",
    "subtype",
    "reference",
    "level",
    "target",
    "probe",
    "marker",
    "trait",
    "model",
    "gene",
    "disease",
    "project",
    "tissue",
    "lineage",
    "modality",
    "contrast",
    "limit",
    "offset",
    "tool",
}
TOOLS = {
    "shared": "Directional recurrence in two or more systems. Preselected bulk genes or panel101. Check BY and Holm as well as BH.",
    "drivers": "System and study contributions to a cross-system estimate. Gene symbols or panel101.",
    "paired": "Exploratory four-disease paired bulk intersection. RAS, PSO, AD, acne are the four discovery comparisons.",
    "saliva": "Four-contrast salivary protein screen with shared controls and related follow-up visits.",
    "gene": "Exact symbol. Report all available signs and null results, including denominators and lineage composition when estimable.",
    "composition": "Broad captured-cell proportions. Adjusted difference in percentage points. Includes untestable groups.",
    "state": "Exploratory 101-gene score in donor pseudobulks. Difference in signed percentile points.",
    "bulk": "Bulk candidate scores in all analysis batches. The correction families differ.",
    "catalog": "Available comparisons, designs, assay types and units. IDs refer to this build only.",
}
WARN = {
    "shared": "Post hoc, not evidence of causation or a therapeutic target. The second ordered directional p-value is used.",
    "drivers": "Representative studies were chosen by sample size per lineage and system. Signs are oriented to the prior bulk panel.",
    "paired": "The four-disease intersection was specified after inspection. See paired_design.tsv. Additional controls are not part of the intersection.",
    "saliva": "Two cross-sectional comparisons in SRM units and two repeated visits in log2 LFQ. No matched untreated arm. Not a treatment effect.",
    "gene": "FDR is local to each test family. Unmeasured and negative results are different. Do not pool effect scales.",
    "composition": "Captured fractions depend on preparation and sampling. The denominator can differ from expression tests.",
    "state": "Exploratory scores. A missing FDR indicates that inference was unavailable.",
    "bulk": "Some specimen IDs, contrasts or studies overlap. A group size is not always a donor count.",
    "catalog": "Comparison keys, not independent studies. Consult selection and overlap notes.",
}
TOOLS.update({k: v[-1] for k, v in routes.items()})
WARN.update({k: v[-1] for k, v in routes.items()})


def query(tool="catalog", **kw):
    if tool not in TOOLS or set(kw) - FIELDS:
        raise ValueError("Unknown tool or parameter")
    limit, offset = kw.pop("limit", 100), kw.pop("offset", 0)
    if type(limit) != int or type(offset) != int or not 1 <= limit <= 500 or offset < 0:
        raise ValueError("Invalid pagination")
    if tool == "gene" and not kw.get("gene"):
        raise ValueError("Supply a gene symbol")
    if any(not isinstance(v, str) or not v.strip() or len(v) > 240 for v in kw.values()):
        raise ValueError("Use a nonempty exact match")
    if tool in routes:
        src, keys, order, note = routes[tool]
        keys = set(keys.split())
    elif tool == "gene":
        src = """SELECT e.*,coalesce(r.n1,f.n1) AS proportion_n1,coalesce(r.n0,f.n0) AS proportion_n0,coalesce(r.effect,f.effect) AS proportion_pp,
   coalesce(r.lo,f.lo) AS proportion_lo,coalesce(r.hi,f.hi) AS proportion_hi,coalesce(r.fdr,f.fdr) AS proportion_fdr,coalesce(r.status,f.status) AS proportion_status,f.global_bh as subtype_global_bh
   FROM evidence e LEFT JOIN composition r ON e.category='single' AND r.job=e.contrast
    AND r.lineage=e.lineage AND r.scope='broad' LEFT JOIN fine_composition f ON e.category='fine' AND f.job=e.contrast AND f.lineage=e.lineage """
        keys = {"gene", "lineage", "project", "contrast", "modality", "tissue", "disease"}
        order = "modality,project,contrast,lineage,feature,id"
    elif tool == "shared":
        src = "SELECT * FROM shared"
        keys = {"gene", "lineage"}
        order = "p,gene,lineage"
    elif tool == "drivers":
        src = "SELECT a.*,d.disease AS disease_name FROM shared_detail a LEFT JOIN diseases d USING(disease_id)"
        keys = {"gene", "lineage", "contrast", "project", "tissue", "disease"}
        order = "gene,lineage,system,contrast"
    elif tool == "paired":
        src = "SELECT symbol AS gene,* FROM paired_genes"
        keys = {"gene"}
        order = "iut_p,symbol"
    elif tool == "saliva":
        src = "SELECT * FROM saliva_screen"
        keys = {"gene"}
        order = "bh20,gene"
    elif tool == "catalog":
        src = "SELECT c.*,b.batch,d.disease AS disease_name FROM comparison c JOIN batch_key b USING(id) LEFT JOIN diseases d USING(disease_id)"
        keys = {"lineage", "project", "contrast", "modality", "tissue", "disease"}
        order = "modality,project,contrast,lineage"
    elif tool == "bulk":
        src = "SELECT b.*,d.disease AS disease_name FROM bulk_scores b LEFT JOIN diseases d USING(disease_id)"
        keys = {"project", "contrast", "tissue", "disease"}
        order = "project,contrast"
    else:
        src = f"""SELECT a.*,a.job AS contrast,s.source AS project,s.file_id,s.tissue,s.disease_id,d.disease AS disease_name,s.selection,s.case_label, COALESCE((select min(k.batch) from comparison j join batch_key k using(id) where j.category='single' and j.contrast=s.job),'descriptive') AS batch,
    CASE WHEN s.suspension='cell' THEN 'scRNA' ELSE 'snRNA' END AS modality,
    CASE WHEN a.job IN ('PD_gum_v3','RA_blood_depth') THEN 'sensitivity' WHEN a.job='ASCVD_cortex' THEN 'comorbidity' ELSE COALESCE(b.role,(select j.role from comparison j where j.category='single' and j.contrast=s.job and j.lineage=a.lineage limit 1),'exploratory') END AS role
   FROM {tool} a JOIN sc_summary s ON s.job=CASE a.job WHEN 'PD_gum_v3' THEN 'PD_gum' WHEN 'RA_blood_depth' THEN 'RA_blood' ELSE a.job END
   LEFT JOIN b2_design b ON a.job=b.job LEFT JOIN diseases d ON s.disease_id=d.disease_id"""
        if tool == "composition":
            src += " WHERE a.scope='broad'"
        keys = {"lineage", "project", "contrast", "modality", "tissue", "disease"}
        order = "project,contrast,lineage"
    if set(kw) - keys:
        raise ValueError("Unsupported filter for this tool")
    clauses = []
    params = []
    for key, value in kw.items():
        v = value.strip()
        if key == "disease":
            clauses.append("""(disease_name=? OR disease_id=? OR instr('|'||disease_id||'|','|'||?||'|')>0 OR
     EXISTS (SELECT 1 FROM diseases d2 WHERE d2.disease=? AND instr('|'||x.disease_id||'|','|'||d2.disease_id||'|')>0))""")
            params.extend([v] * 4)
        elif key == "lineage" and tool in ("gene", "catalog") and "|" not in v:
            clauses.append(
                "(lineage=? collate nocase or substr(lineage,1,instr(lineage,'|')-1)=? collate nocase)"
            )
            params.extend([v, v])
        elif key == "project":
            clauses.append(
                "(project=? COLLATE NOCASE OR substr(project,instr(project,'/')+1)=? COLLATE NOCASE)"
            )
            params.extend([v, v])
        else:
            clauses.append(key + "=? COLLATE NOCASE")
            params.append(v)
    sql = " FROM (" + src + ") x" + (" WHERE " + " AND ".join(clauses) if clauses else "")
    c = sqlite3.connect(DB.as_uri() + "?mode=ro&immutable=1", uri=True)
    c.row_factory = sqlite3.Row
    try:
        c.execute("pragma query_only=on")
        n = c.execute("SELECT count(*)" + sql, params).fetchone()[0]
        rs = [
            dict(r)
            for r in c.execute(
                "SELECT *" + sql + " ORDER BY " + order + " LIMIT ? OFFSET ?",
                params + [limit, offset],
            )
        ]
    finally:
        c.close()
    req = dict(tool=tool, **kw, limit=limit, offset=offset)
    sig = hashlib.sha256(json.dumps(req, sort_keys=True).encode()).hexdigest()
    return dict(
        snapshot="HiMOHub-stage3-20261218",
        request=req,
        request_sha256=sig,
        status="ok" if n else "no_match",
        total=n,
        next_offset=offset + limit if offset + limit < n else None,
        caution=WARN[tool],
        rows=rs,
    )


def respond(obj):
    try:
        if not isinstance(obj, dict):
            raise ValueError("Expected a JSON object")
        ans = query(**obj)
        print(json.dumps(ans, ensure_ascii=False, allow_nan=False), flush=True)
    except (ValueError, TypeError) as e:
        print(json.dumps(dict(status="invalid_request", error=str(e))), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(
        description="HiMOHub read-only research tools. --jsonl reads one request per line."
    )
    p.add_argument("--jsonl", action="store_true")
    p.add_argument("--schema", action="store_true")
    for k in sorted(FIELDS):
        p.add_argument("--" + k, type=int if k in ("limit", "offset") else str)
    a = vars(p.parse_args())
    if a.pop("jsonl"):
        for line in sys.stdin:
            try:
                respond(json.loads(line))
            except json.JSONDecodeError:
                respond(None)
    elif a.pop("schema"):
        print(
            json.dumps(
                dict(
                    tools=TOOLS,
                    filters=sorted(FIELDS),
                    example={"tool": "gene", "gene": "SLC2A3", "contrast": "PD_gum"},
                )
            )
        )
    else:
        if a.get("gene") and not a.get("tool"):
            a["tool"] = "gene"
        respond({k: v for k, v in a.items() if v is not None})
