from common import *


def flagblocks(jobs):
    from itertools import combinations

    prevblk = {r["project"]: r["block_id"] for r in prev if "modeled" in r["status"]}
    new = {r["project"]: r["block_id"] for r in jobs}
    m = {**prevblk, **new}
    overlap = [
        x
        for x in read("array_overlap_review.tsv")
        if x["high_r_reciprocal"] and int(x["high_r_reciprocal"]) > 0
    ]
    for row in overlap:
        a, b = row["a"], row["b"]
        first = a if a in prevblk or b not in prevblk else b
        second = a if b == first else b
        old, target = m[second], m[first]
        for p in m:
            if m[p] == old:
                m[p] = target
        row["action"] = "shared_array_pattern"
    groups = defaultdict(list)
    for pr, blk in m.items():
        groups[blk].append(pr)
    matched = {frozenset([r["a"], r["b"]]) for r in overlap}
    for blk, prs in groups.items():
        for a, b in combinations(sorted(prs), 2):
            if (a in new or b in new) and frozenset([a, b]) not in matched:
                overlap.append(
                    dict(
                        platform="",
                        a=a,
                        b=b,
                        n_probe="",
                        best_r="",
                        near_identity="",
                        high_r_reciprocal="",
                        action="shared_origin_or_transitive",
                    )
                )
    for r in overlap:
        r["block_id"] = m[r["a"]]
    for r in jobs:
        p = r["project"]
        r["block_id"] = m[p]
        if len(groups[m[p]]) > 1:
            r["notes"] = (r["notes"] + " | check overlap_flags.tsv").strip(" |")
        if p == "GEO/GSE89843":
            r["notes"] = r["notes"].replace(" | first available GSM per donor", "")
    if overlap:
        write("overlap_flags.tsv", overlap)
    else:
        Path("overlap_flags.tsv").write_text(
            "platform\ta\tb\tn_probe\tbest_r\tnear_identity\thigh_r_reciprocal\taction\tblock_id\n"
        )
    write(
        "reuse_blocks.tsv",
        [
            dict(
                project=p,
                block_id=b,
                n_modeled=len(groups[b]),
                linked_projects="|".join(sorted(set(groups[b]) - {p})),
                origin="assay_comparisons" if p in new else "earlier",
            )
            for p, b in m.items()
        ],
    )


def audit(by, jobs, staged):
    gaps = {
        "GEO/GSE143754": "胰腺肿块的对照为肿瘤相邻组织，缺少可核实的非肿瘤胰腺组织对照",
        "GEO/GSE147608": "仅 2 条 NOS/MAS 混合标签，不能作 3 个以上独立 MAS 病例",
        "GEO/GSE37388": "双通道芯片 ch2 仅 1 个样本标记 MAS，ch1 是通用参考",
        "GEO/GSE57253": "NLRC4-MAS 7 个时点属于同一名患者，不能当作 7 名病例",
        "GEO/GSE271586": "已汇总 47 个 PBMC FPKM。分属 10 名减激素受试者，缺公开可确认的配对键，单列描述性汇总",
        "GEO/GSE71989": "仅 1 个明确慢性胰腺炎样本",
        "GEO/GSE91035": "仅 2 个明确慢性胰腺炎，未将 benign 自动归为炎症",
        "GEO/GSE130563": "腹直肌，临床对照为其他多种手术疾病，未见可用健康对照",
        "GEO/GSE21440": "仅 1 个慢性胰腺炎来源成纤维细胞样本",
        "GEO/GSE172168": "2 个胰腺炎样本与 2 个肿瘤样本",
        "GEO/GSE292999": "规范化副本大小与原始文件目录字节数不同，转录本与分组另核对",
        "GEO/GSE100624": "首选文件仅含 5 行 HTSeq 汇总指标，无逐基因数据",
        "GEO/GSE199046": "仅有 2310 个输入特征，未达 4001 个可映射基因的标准",
        "GEO/GSE108109": "病例与对照批次前缀分离，作者既往做过批次校正，无法核实剩余混杂",
        "GEO/GSE108112": "需核实 ANCA 与其他肾病对照的配套批次，不能视为与 GSE108109 独立",
        "GEO/GSE224044": "检测到完全相同的表达谱，独立生物样本数存疑",
    }
    plans = read("design.tsv")
    done = {x["contrast"] for x in jobs}
    miss = []
    per = defaultdict(list)
    bad = defaultdict(list)
    for x in read("design_holds.tsv"):
        bad["GEO/" + x["contrast"].split("__")[0]].append(x["reason"])
    for fp in sorted(Path("logs").glob("fit?.log")):
        for l in fp.read_text().splitlines():
            if not l.startswith(("FIT_ERROR ", "READ_ERROR ")):
                continue
            k, v, msg = l.split(" ", 2)
            for r in plans:
                if (k == "FIT_ERROR" and r["contrast"] == v) or (
                    k == "READ_ERROR" and r["project"] == "GEO/GSE" + v
                ):
                    per[r["project"]].append(msg.strip())
                    miss.append(
                        dict(contrast=r["contrast"], project=r["project"], reason=msg.strip())
                    )
    assert {r["contrast"] for r in miss} == {r["contrast"] for r in plans} - done
    write("model_holds.tsv", miss)
    new = {r["project"]: r for r in read("matrix_review.tsv") + read("new_review.tsv")}
    meta = {"GEO/GSE" + r["g"]: r for r in read("profiles.tsv")}
    results = []
    for p, r in remain.items():
        x = prior[p]
        v = new.get(p, {})
        q = meta.get(p, {})
        stage = "index_and_metadata"
        t = r["status"]
        z = r["reason"]
        details = ""
        if p in staged:
            stage = "matrix_sha256"
        if v:
            stage = "matrix_preview"
        if p in bad:
            stage = "design_gate"
            t = "design_gate"
            z = "分组门控未通过，" + " | ".join(sorted(set(bad[p])))
        if p in per:
            stage = "model_qc"
            t = "model_qc_hold"
            z = "质控拦截，" + " | ".join(sorted(set(per[p])))
        if p in by:
            a = by[p]
            t = "assay_comparisons_modeled"
            stage = "tested"
            z = "通过 " + str(len(a)) + " 项分析，详见 summary.tsv"
        elif p in gaps:
            z = gaps[p]
            if p in ("GEO/GSE271586", "GEO/GSE57253"):
                t = "descriptive_only"
                stage = "descriptive_panel"
            elif p in per:
                t = "model_qc_hold"
            else:
                t = "manual_review_hold"
        elif p not in per and p not in bad:
            if q.get("shared", "0") != "0":
                t = "prior_sample_reuse"
                z = "发现先前已入模 GSM，需先核清新增样本及复用边界"
            elif p in staged and not v:
                t = "needs_column_link"
                z = "已核对源文件，常规解析器未定位足够可验证样本列或不是单表格式"
            elif v and int(v["n"]) < 6:
                t = "insufficient_linked_columns"
                z = "可验证数值列少于 6 个"
            elif v and not (set(r["platforms"].split("|")) & avail) and int(v["array"]):
                t = "platform_review"
                z = "平台不在已冻结的可用基因映射表或可映射探针不足，另需核对版本和探针"
            elif v and int(v["array"]) == 0 and float(v["fraction"]) > 0:
                t = "scale_review"
                z = "存在非整数矩阵，尚未确认表达尺度或合格分组"
            elif not p.startswith("GEO/"):
                stage = "non_GEO_index"
                z = "非 GEO 来源，需独立样本与文件键。" + z
        if q:
            for k in ["disease_raw", "source_name", "tissue_raw"]:
                d = json.loads(q[k])
                if 1 < len(d) <= 20:
                    details = " | ".join(
                        f"{key}: {n}" for key, n in sorted(d.items(), key=lambda kv: -kv[1])[:4]
                    )
                    break
        results.append(
            dict(
                project=p,
                disease_ids=r["disease_ids"],
                modality=r["modality"],
                previous=r["status"],
                stage=stage,
                status=t,
                reason=z,
                n_contrasts=len(by.get(p, [])),
                n_metadata=x["n_metadata"],
                n_donor_labels=x["n_donor_labels"],
                n_shared_previous_gsm=q.get("shared", ""),
                n_verified_columns=v.get("n", ""),
                group_examples=details,
                platform=r["platforms"],
                file_id=staged.get(p, {}).get("file_id", ""),
                block_id=by[p][0]["block_id"] if p in by else r["block_id"],
                title=x["title"],
            )
        )
    assert len(results) == len(set(r["project"] for r in results)) == 759
    write("registry.tsv", results)
    return results
