"""Local evidence retrieval. No untrusted SQL. One JSON result per invocation."""

from shared import *
from argparse import ArgumentParser


def query(action, term, site=None, program=None, omit=None):
    conn = db(root / "bulk_contrasts.sqlite")

    def sql(q, *p):
        return [dict(r) for r in conn.execute(q, p)]

    x = term.strip()
    rec = dict(
        action=action,
        term=x,
        version="bulk_contrasts_20261218",
        state="no_eligible_records",
        evidence={},
        limits=[],
    )
    out = rec["evidence"]
    why = rec["limits"]
    if action == "gene":
        x = x.upper()
        out["genetic_gene"] = sql("select * from genetic_gene where gene=?", x)
        out["genetic_coloc"] = sql(
            "select gene,trait,context,cell_label,term,h4,gwas_p,gwas_lead,strict_support from genetic_coloc where gene=? and h4>=.8 order by h4 desc limit 20",
            x,
        )
        out["genetic_alternatives"] = sql(
            "select distinct a.* from genetic_alternatives a join genetic_alternatives b using(trait,gwas_lead) where b.gene=? and a.gene!=?",
            x,
            x,
        )
        out["genetic_matched_trait"] = sql("select * from genetic_matched_trait where gene=?", x)
        out["cells_genome"] = sql(
            "select gene,lineage,models,n_disease,n_tissue,dir_tissue,q_tissue,holm_tissue,q_outside_gut,q_outside_blood from cells_genome where gene=? order by q_tissue is null,q_tissue",
            x,
        )
        out["cells_gut_plus_other"] = sql(
            "select * from cells_gut_plus_other where gene=? order by q", x
        )
        out["bridge_all"] = sql(
            "select * from bridge_all where gene=? order by q_all,q,p limit 25", x
        )
        keys = sorted({v for r in out["bridge_all"] for v in r["models"].split("|")})
        out["bridge_models"] = sum(
            (sql("select * from bridge_models where key=?", v) for v in keys), []
        )
        out["bridge_renal_bridge"] = sql(
            "select * from bridge_renal_bridge where gene=? and status='estimated' order by q", x
        )
        out["bridge_saliva_specificity"] = sql(
            "select * from bridge_saliva_specificity where gene=?", x
        )
        out["therapy_replication"] = sql(
            "select * from therapy_replication where type='gene' and feature=?", x
        )
        why.extend(
            [
                "缺失表示该分析没有可报告的记录。表达变化不能确定功能方向。",
                "H4 对应特定表型和细胞。同一位点可能支持多个基因。返回 H4≥0.8 的前20行及跨组学前25项。",
                "跨组学 q 为组内校正，q_all 为全量校正。",
            ]
        )
    elif action == "program":
        out["atlas_shared"] = sql(
            "select * from atlas_shared where program=? collate nocase and exclude='all'", x
        )
        out["atlas_shared_worst"] = sql(
            "select * from atlas_shared_worst where program=? collate nocase", x
        )
        out["atlas_meta"] = sql(
            "select * from atlas_meta where program=? collate nocase order by design,disease_id,compartment",
            x,
        )
        out["atlas_paired_tissue"] = sql(
            "select * from atlas_paired_tissue where program=? collate nocase", x
        )
        out["therapy_replication"] = sql(
            "select * from therapy_replication where type='program' and feature=? collate nocase", x
        )
        why.append(
            "q3 检验至少三种疾病同向，q 检验三个组织类别各至少两病同向。横断面标准分与治疗百分位点不可加总。"
        )
    elif action == "treatment":
        out["therapy_models"] = sql(
            "select * from therapy_models where drug=? collate nocase or project=? or disease_id=?",
            x,
            x,
            x,
        )
        out["therapy_programs"] = []
        out["therapy_controlled"] = []
        out["therapy_response_results"] = []
        for r in out["therapy_models"]:
            if r["role"] == "reference":
                continue
            for name, key in [
                ("therapy_programs", "program"),
                ("therapy_controlled", "feature"),
                ("therapy_response_results", "feature"),
            ]:
                cond = (
                    (" and " + key + "=? collate nocase")
                    if program
                    else ("" if name == "therapy_programs" else " and type='program'")
                )
                out[name] += sql(
                    "select * from " + name + " where model=?" + cond,
                    r["model"],
                    *([program] if program else []),
                )
        why.append(
            "模型目录保留全部匹配干预。单臂前后、组间变化差及应答分层分表。不能将用药后关联解释为基线预测。"
        )
    elif action == "contrast":
        out["comparison_effect"] = sql(
            "select * from comparison_effect where idx=? or contrast=?", x, x
        )
        out["atlas_coverage"] = sql("select * from atlas_coverage where idx=?", x)
    elif action == "disease":
        out["atlas_disease"] = sql(
            "select * from atlas_disease where disease_id=? or disease=?", x, x
        )
        if out["atlas_disease"]:
            dx = out["atlas_disease"][0]["disease_id"]
            out["atlas_meta"] = sql("select * from atlas_meta where disease_id=?", dx)
            out["atlas_tissue"] = sql("select * from atlas_tissue where disease_id=?", dx)
            out["cells_registry"] = sql(
                "select * from cells_registry where disease_id=? and selection='primary'", dx
            )
            out["therapy_models"] = sql("select * from therapy_models where disease_id=?", dx)
            out["bridge_models"] = sql("select * from bridge_models where disease_id=?", dx)
            why.append("目录收录不保证有合格模型。样本数和同人配对使用次数不能跨比较相加。")
    elif action == "recompute":
        if not site or not program:
            raise ValueError("recompute requires --site and --program")
        from synthesis import meta, partial

        rows = sql(
            "select project,idx,block,n1,n0,effect,se,p from atlas_representatives where disease_id=? and compartment=? collate nocase and program=? collate nocase and design='case_ref'",
            x,
            site,
            program,
        )
        exclude = set()
        if omit:
            exclude = {
                r["block"]
                for r in sql(
                    "select block from atlas_contrasts where project=? or project=?",
                    omit,
                    "GEO/" + omit,
                )
            }
            if not any(z["block"] in exclude for z in rows):
                raise ValueError("omitted project not represented in this comparison")
        a = [r for r in rows if r["block"] not in exclude]
        out["sources"] = a
        out["omitted"] = [r for r in rows if r["block"] in exclude]
        if len(a) >= 2:
            out["rerun"] = [dict(k=len(a), **meta(a), rep_p=partial(a)[0])]
        else:
            rec["state"] = "too_few_sources"
        why.append("剔除项目所在的整个来源组。重算结果只有原始 P 值。")
    else:
        raise ValueError(action)
    if rec["state"] == "no_eligible_records" and any(
        v for k, v in out.items() if k != "atlas_disease"
    ):
        rec["state"] = "records_returned"
    conn.close()
    return rec


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("action", choices="gene program disease treatment contrast recompute".split())
    p.add_argument("term")
    for k in ["program", "site", "omit"]:
        p.add_argument("--" + k)
    a = p.parse_args()
    if (
        (a.omit or a.site)
        and a.action != "recompute"
        or a.program
        and a.action not in ("treatment", "recompute")
    ):
        p.error("unsupported filter for this action")
    try:
        print(json.dumps(query(**vars(a)), ensure_ascii=False, allow_nan=False, indent=2))
    except ValueError as e:
        p.error(str(e))
