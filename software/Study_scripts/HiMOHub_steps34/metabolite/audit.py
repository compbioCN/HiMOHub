from common import *
from collections import Counter, defaultdict
import numpy as np

notes = {
    "ST004138": "同一批 117 个粪便样本正负模式。供者栏为同一代码。以未知匹配条件估计均值界限。无配对推断。",
    "ST001121": "43 份间质性膀胱炎尿样。无对照。仅描述。",
    "MTBLS524": "58 个唾液样本，14 条谱峰，强度单元格全部为空。",
    "ST000218": "共享健康对照，受试者字段重复。按标本探索。",
    "ST000899": "克罗恩病及溃疡性结肠炎共用健康对照。四种模式同源。",
    "ST001639": "四种模式同源。调整性别和当前或既往吸烟。",
    "ST001949": "RA 对照横断面比较。未配对 MTX 后样本。部分注释未唯一匹配。",
    "ST002732": "同一 SLE 项目内钙化分层，公用 Null 对照。",
    "ST002949": "各表测量覆盖不同，按表纳入。跨文件参与者重叠情况未知。",
    "ST005390": "两个模式同一批受试者，组间比较 12 个月相对基线的变化，注射顺序有组别聚集。",
    "ST000785": "同一批受试者两个随访，使用各自完整配对。",
    "MTBLS16284": "孕妇唾液。比较牙周炎与牙龈炎。原始表逐特征缩放。",
    "MTBLS6039": "同一血清项目双模式。排除前列腺癌和增生，负离子模式对全局强度敏感。",
    "MTBLS8357": "同批牙龈上皮样本，GC 和 LC 都对整体强度敏感。",
    "MTBLS10392": "源表 3343 行 reliability 为 level4，命名暂作信号标签。排除 14 份质控。",
    "MTBLS4684": "同名脂质保留峰级，不能按名字合并。",
}
inv = {r["project"]: r for r in read(prev / "inventory.tsv")}
A = list(read("assays.tsv"))
S = list(read("samples.tsv.gz"))
F = list(read("features.tsv.gz"))
E = list(read("evidence.tsv.gz"))
C = list(read("summary.tsv"))
M = list(read("modelsamples.tsv.gz"))
D = list(read("description.tsv.gz"))
B = list(read("bounds.tsv.gz"))
R = {r["feature_key"]: r for r in F}
assert len(R) == len(F)
for z in A:
    fid = z["file_id"]
    f = [v for v in F if v["file_id"] == fid]
    s = [v for v in S if v["file_id"] == fid]
    a = np.load("input/" + fid[:16] + ".npz")
    assert list(a["feature_keys"]) == [v["feature_key"] for v in f] and list(a["sample_keys"]) == [
        v["sample_key"] for v in s
    ]
    assert np.isfinite(a["values"]).sum() == int(z["finite"]) and a["values"].shape == (
        len(f),
        len(s),
    )
assert len(C) == 37 and len(E) == 12829 and len(B) == 1728 and len(D) == 5377
assert len(set((v["contrast"], v["feature_key"]) for v in E)) == len(E)
assert all(R[v["feature_key"]]["file_id"] == v["file_id"] for v in E + B + D)
assert all(R[v["feature_key"]]["feature"] == v["feature"] for v in E)
assert all(R[v["profile_group"]]["file_id"] == v["file_id"] for v in E)
links = {(v["file_id"], v["sample_key"]) for v in S}
mapping = {v["sample_key"]: v["specimen_key"] for v in S}
assert all(mapping[v["sample_key"]] == v["specimen_key"] for v in S)
for v in M:
    v["specimen_key"] = mapping[v["sample_key"]]
    v["followup_specimen_key"] = mapping.get(v["followup_sample_key"], "")
    v["analysis_key"] = v["specimen_key"] if v["unit"] == "specimen" else v["unit_id"]
assert len({(v["contrast"], v["analysis_key"]) for v in M}) == len(M)
write("modelsamples.tsv.gz", M)
assert all(
    (v["file_id"], k) in links for v in M for k in (v["sample_key"], v["followup_sample_key"]) if k
)
for q in C:
    tag = q["contrast"]
    hits = [r for r in E if r["contrast"] == tag]
    x = [v for v in M if v["contrast"] == tag]
    assert len(hits) == int(q["n_tests"]) and sum(int(r["stable"]) for r in hits) == int(
        q["n_stable"]
    )
    assert len(x) == int(q["n1"]) + int(q["n0"]) == len({r["unit_id"] for r in x})
    assert int(q["n1"]) == sum(int(v["is_case"]) for v in x)
registry = []
overlaps = []
labels = []
for p in sorted({v["project"] for v in A}):
    k = p.split("/")[-1]
    a, s, c, m = ([v for v in rows if v["project"] == p] for rows in (A, S, C, M))
    t = inv[p]
    fix = notes.get(
        k,
        "三项化脓性汗腺炎项目可能复用供者，按项目内标本探索。"
        if k.startswith("OMIX")
        else "按文件中的病例对照标本建模。",
    )
    for f, g in itertools.combinations(a, 2):
        ids = [{q["specimen_key"] for q in s if q["file_id"] == j["file_id"]} for j in (f, g)]
        overlaps.append(
            dict(
                project=p,
                level="assay_column",
                left=f["file"],
                right=g["file"],
                n_left=len(ids[0]),
                n_right=len(ids[1]),
                n_intersection=len(ids[0] & ids[1]),
            )
        )
    for f, g in itertools.combinations(c, 2):
        ids = [{q["analysis_key"] for q in m if q["contrast"] == j["contrast"]} for j in (f, g)]
        overlaps.append(
            dict(
                project=p,
                level="model_unit",
                left=f["contrast"],
                right=g["contrast"],
                n_left=len(ids[0]),
                n_right=len(ids[1]),
                n_intersection=len(ids[0] & ids[1]),
            )
        )
    registry.append(
        dict(
            project=p,
            disease_ids=t["disease_ids"],
            title=t["title"],
            url=t["url"],
            status="replayed"
            if c
            else "metadata_only"
            if k == "MTBLS524"
            else "description_and_bounds"
            if k == "ST004138"
            else "description",
            n_assays=len(a),
            n_features=sum(int(r["n_features"]) for r in a),
            n_columns=len(s),
            n_distinct_column_keys=len({r["sample_key"] for r in s}),
            n_specimen_keys_incl_qc=len({r["specimen_key"] for r in s}),
            n_models=len(c),
            n_model_observations=len(m),
            n_project_model_keys=len({v["analysis_key"] for v in m}),
            n_model_sample_keys=len(
                {u for v in m for u in (v["specimen_key"], v["followup_specimen_key"]) if u}
            ),
            unit="|".join(sorted({v["unit"] for v in m})),
            notes=fix,
        )
    )
write("registry.tsv", registry)
write("overlap.tsv", overlaps)
for tag in sorted({r["contrast"] for r in E}):
    rows = [v for v in E if v["contrast"] == tag]
    grouped = defaultdict(list)
    for v in rows:
        feat = R[v["feature_key"]]
        grouped[feat["identification_level"], feat["class_basis"], feat["source_class"]].append(v)
    for (level, basis, cl), vals in sorted(grouped.items()):
        labels.append(
            dict(
                contrast=tag,
                identification_level=level,
                class_basis=basis,
                source_class=cl,
                n_rows=len(vals),
                n_BH05=sum(float(r["fdr"]) < 0.05 for r in vals),
                n_stable_positive=sum(r["stable"] == "1" and float(r["effect"]) > 0 for r in vals),
                n_stable_negative=sum(r["stable"] == "1" and float(r["effect"]) < 0 for r in vals),
            )
        )
write("class_counts.tsv", labels)
S0 = [r for r in C if r["panel_offset_effect"]]


def total(k, d=C):
    return sum(int(v[k]) for v in d)


report = dict(
    projects=len(registry),
    by_status=Counter(v["status"] for v in registry),
    assays=len(A),
    source_columns_incl_qc=len(S),
    source_keys_incl_qc=len(set(v["sample_key"] for v in S)),
    specimen_keys_incl_qc=len(set(mapping.values())),
    features=len(F),
    finite_values=total("finite", A),
    model_sample_keys=total("n_model_sample_keys", registry),
    model_observations=len(M),
    model_keys=total("n_project_model_keys", registry),
    contrasts=len(C),
    estimates=len(E),
    n_BH05=total("n_BH05"),
    stable=total("n_stable"),
    stable_profiles=total("n_stable_profiles"),
    panel_models=len(S0),
    stable_profiles_with_panel_test=total("n_stable_profiles", S0),
    stable_profiles_remaining_after_panel_test=total("n_stable_profiles_panel_concordant", S0),
    stable_by_label=Counter(v["label_caution"] for v in E if v["stable"] == "1"),
    ambiguous_labels=total("duplicate_name_rows", A),
    same_profile_rows=total("exact_numeric_duplicates", A),
    annotation=Counter(v["annotation"] for v in F),
    class_basis=Counter(v["class_basis"] for v in F),
    unambiguous_raw_id_rows={
        k: sum(bool(v[k]) for v in F) for k in ["db_id", "hmdb", "kegg", "pubchem"]
    },
    groups=len(list(read("groups.tsv"))),
    descriptive_rows=len(D),
    bounds=len(B),
    bounds_direction=Counter(v["log2_direction"] for v in B),
    n_both_scales=sum(
        v["log2_direction"] != "undetermined" and v["log2_direction"] == v["native_direction"]
        for v in B
    ),
    checks="passed",
)
print(json.dumps(report, indent=2))
Path("verification.json").write_text(json.dumps(report, indent=2) + "\n")
