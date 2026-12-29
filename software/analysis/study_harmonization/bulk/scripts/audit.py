"""Document all screening units, primary obstacles and potential reuse."""

from common import *
from itertools import combinations


def audit(by, jobs, staged):
    held = defaultdict(list)
    attempt = defaultdict(list)
    des = read("design.tsv")
    for r in read("design_holds.tsv"):
        held["GEO/" + r["contrast"].split("__")[0]].append(r["reason"])
    for r in des:
        attempt[r["project"]].append(r["contrast"])
    status = Counter()
    records = []
    maps = {x["platform"] for x in read("platforms.tsv") if int(x["n_mapped"]) >= 6000} | {
        "GPL570",
        "GPL13158",
    }
    annotations = {x["project"]: x for x in read("matrix_review.tsv")}
    info = {
        r["project"]: r
        for r in q(
            """select project, count(*) as n, count(distinct donor_id) as ndu, sum(group_label='case') n_case,sum(group_label='healthy_label') n_healthy,sum(time_raw is not null) n_time,sum(treatment_raw is not null) n_treatment,sum(organism='Homo sapiens') as n_human from main.geo_samples group by project"""
        )
    }
    table = []
    checkpoints = []
    error = {}
    failed = []
    for fp in sorted(Path("logs").glob("fit?.log")):
        for l in fp.read_text().splitlines():
            if l.startswith("FIT_ERROR "):
                _, k, msg = l.strip().split(" ", 2)
                error[k] = msg
            if l.startswith("READ_ERROR "):
                _, k, msg = l.strip().split(" ", 2)
                for ctag in attempt["GEO/GSE" + k]:
                    error[ctag] = msg
    for r in des:
        tag = r["contrast"]
        if not any(u["contrast"] == tag for u in by.get(r["project"], [])):
            assert tag in error, ("incomplete fit", tag)
            failed.append(dict(contrast=tag, project=r["project"], reason=error[tag]))
    write("model_holds.tsv", failed)
    for orig in prev:
        x = orig.copy()
        pr = x["project"]
        b = bps[pr]
        n = info.get(pr, {})
        scale = b["best_scale_hint"] or ""
        f = b["best_file"]
        cl = {r["sample_id"] for r in links.get(pr, ())}
        stage = "metadata_and_matrix_index"
        if pr in staged:
            stage = "matrix_staged"
        if pr in held:
            stage = "arm_review"
        if pr in attempt:
            stage = "fit_attempt"
        if "modeled" in x["status"]:
            stage = "prior_result"
        elif pr in by:
            x.update(
                status="study_harmonization_modeled",
                reason="通过本轮模型和矩阵核查，复用限制见 contrasts.tsv 及 overlap_flags.tsv",
                block_id=by[pr][0]["block_id"],
                n_contrasts=len(by[pr]),
            )
            stage = "included"
        elif pr in attempt:
            m = " ".join(error[t] for t in attempt[pr])
            reason = (
                "有效映射基因不足 4001 个"
                if "length(ok)" in m
                else "完整特征占比不超过 90%"
                if "mean(good)" in m
                else m[:100]
            )
            x.update(status="model_qc_hold", reason="模型质控未通过，" + reason)
        elif pr in held:
            if pr == "GEO/GSE213842":
                x.update(
                    status="arm_hold",
                    reason="MeRIP 的 IP 与输入文库不得混用，仅两位 RA 与两位健康供者",
                )
            elif pr == "GEO/GSE159751":
                x.update(
                    status="arm_hold",
                    reason="CD 组全部接受 MitoTempo，对照组全部为 vehicle，诊断和处理完全混杂",
                )
            else:
                x.update(
                    status="arm_hold",
                    reason="分组或信号审查未通过，" + " / ".join(sorted(set(held[pr]))),
                )
        elif x["status"] in [
            "species_review",
            "shared_source",
            "population_review",
            "pooling_review",
            "targeted_review",
        ]:
            pass
        elif not f:
            x.update(
                status="resolve_matrix",
                reason="索引未定位常规矩阵，文件分类 " + str(b["file_classes"] or "unknown")[:115],
            )
        elif b["source"] != "GEO":
            x.update(status="sample_review", reason="非 GEO 存储，需链接原始样本表及诊断编码")
        elif n.get("n_human", 0) < 6:
            x.update(status="sample_review", reason="匹配到的人源样本记录少于 6 条")
        elif scale == "deposited_signal" and not set((b["platforms"] or "").split("|")) & maps:
            x.update(
                status="platform_review",
                reason="现有注释未能覆盖该平台或标识层级，" + str(b["platforms"] or "unknown")[:80],
            )
        elif scale in (
            "abundance_or_mixed",
            "recount_gene_sums",
            "transformed_name",
            "unknown",
            "array_supplement",
        ):
            x.update(
                status="review_scale", reason="原始计数或芯片处理尺度未确认，信号类型 " + scale
            )
        elif len(cl) < 6:
            x.update(
                status="resolve_matrix",
                reason="首选矩阵匹配到的数值样本列少于 6 个，需另核列名或合并多个文件",
            )
        elif pr in staged and pr not in annotations:
            x.update(status="resolve_matrix", reason="暂存矩阵为特殊格式或列名映射不完整")
        elif n.get("n_time", 0) and n.get("n_time") > 2:
            x.update(status="design_review", reason="时间或重复取样的独立性及基线比较待核实")
        elif n.get("n_treatment", 0) and n.get("n_treatment") > 2:
            x.update(status="design_review", reason="存在处理或干预字段，尚未确认可比样本或配对")
        elif (n.get("n_case") or 0) < 3 or (n.get("n_healthy") or 0) < 3:
            x.update(
                status="design_review",
                reason="初筛病例或健康标签不足 3 份，需核对标题及其他比较条件",
            )
        else:
            x.update(
                status="design_review",
                reason="有病例与健康候选，尚未逐份确认组织、个体、条件及分组",
            )
        table.append(x)
        checkpoints.append(
            dict(
                project=pr,
                stage=stage,
                previous=orig["status"],
                decision=x["status"],
                reason=x["reason"],
                n_contrasts=x["n_contrasts"],
                n_metadata=n.get("n", ""),
                case_tags=n.get("n_case", ""),
                healthy_tags=n.get("n_healthy", ""),
                n_donor_labels=n.get("ndu", ""),
                n_time_fields=n.get("n_time", ""),
                n_treatment_fields=n.get("n_treatment", ""),
                n_linked_preview=len(cl) if pr in remain else "",
                n_verified_columns=annotations.get(pr, {}).get("n", ""),
                best_file=f or "",
                scale_hint=scale,
                platforms=b["platforms"] or "",
                alignment=b["alignment"] or "",
                title=b["title"] or "",
            )
        )
    assert len(table) == len(set(r["project"] for r in table)) == 1131
    assert all(x["reason"] for x in table)
    write("registry.tsv", table)
    write("project_disposition.tsv", checkpoints)
    return table


def flagblocks(jobs):
    overlap = [
        x
        for x in read("array_overlap_review.tsv")
        if x["high_r_reciprocal"] and int(x["high_r_reciprocal"]) > 0
    ]
    final = {r["project"] for r in jobs}
    prevblk = {r["project"]: r["block_id"] for r in prev if "modeled" in r["status"]}
    mapping = {r["project"]: r["block_id"] for r in jobs}
    for row in overlap:
        p, q = row["a"], row["b"]
        if p in prevblk:
            base = prevblk[p]
        elif q in prevblk:
            base = prevblk[q]
        else:
            base = mapping[p]
        for k in (p, q):
            if k in mapping:
                old = mapping[k]
                for s, v in list(mapping.items()):
                    if v == old:
                        mapping[s] = base
        row["action"] = "shared_block"
        row["block_id"] = base
    flagged = {x[k] for x in overlap for k in ("a", "b")}
    write("overlap_flags.tsv", overlap)
    for r in jobs:
        k = r["project"]
        if k in flagged:
            r["block_id"] = mapping[k]
            r["notes"] = (r["notes"] + " | potential sample reuse; see overlap_flags.tsv").strip(
                " |"
            )
