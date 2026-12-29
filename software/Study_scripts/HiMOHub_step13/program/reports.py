from helpers import *
import json

names = ["F2", "F3", "S2", "S3", "S4"]
panels = pd.concat([df(k + "_panels") for k in names], ignore_index=True)
for k in names:
    info = json.loads((here.parent / "output" / k / (k + ".json")).read_text())
    assert [k + i for i in info["boxes"]] == panels.query("figure==@k").panel.tolist()
for f in panels.data:
    assert (here.parent / f).is_file()
put(panels, "panels")
# Verify numerical anchors against saved model tables.
pc = df("pc_disease")
assert (
    len(pc) == 3034
    and (pc.q < 0.05).sum() == 10
    and set(pc[pc.q < 0.05].program) == {"PF004", "PF011", "PF014", "PF016"}
)
paired = (
    df("paired_scores")
    .query("pair==0")
    .merge(df("ifn")[["p", "dx", "block"]], on=["p", "dx"])
    .merge(read("viz/used.tsv", here9)[["sid", "donor"]])
)
assert (
    len(paired) == paired.donor.nunique() == 790
    and paired.block.nunique() == 13
    and paired.dx.nunique() == 11
)
assert np.allclose(df("ifn_pooled").beta, [0.606, 0.777, 0.409], atol=0.00051)
assert len(df("identity").query("expected==lineage and q<.05")) == 53
r = df("same_tissue").groupby(["lineage", "tissue", "modality"]).score.median().unstack().dropna()
assert len(r) == 22 and r.min().min() > 0
assert len(df("matched")) == 378
assert (df("matched").query('cluster=="MonoMac.06" and program=="C1Q" and q<.05').n.sum()) == 105
assert df("specificity").block.nunique() == 91
edges = df("cross_network")
links = df("network")
v = df("network_votes")
r = df("rewiring")
assert (
    len(edges) == 4392
    and (edges.q < 0.05).sum() == 51
    and len(links) == 17690
    and links.p_d.notna().sum() == 4609
)
assert (
    v.stable.sum() == 26
    and (
        v.stable & v.edge.str.count("PF004").eq(2) & ~v.edge.str.contains("Epithelial|Plasma")
    ).sum()
    == 10
)
assert not links.duplicated(["edge", "block"]).any()
assert len(r) == 40 and (r.edge.str.count("PF001") == 2).sum() == 10
assert all(
    not set(row.genes_l.split("|")) & set(row.genes_r.split("|"))
    for row in df("edge_genes").itertuples()
)
assert (df("replicated").query('mode=="rewiring"').q < 0.05).sum() == 0
assert df("communities").module.nunique() == 8
assert df("abundance_deltas").query('mode=="parent"').n.sum() == 443
assert len(df("abundance_bridge")) == 36
results = [
    [
        "F2",
        "髓系细胞和淋巴细胞共享不同的炎症程序",
        "排除对应病种来源后，3,034 个可检验的程序与细胞身份组合中，10 个在至少两个病种和两个来源组中同向升高，跨病检验 BH q < 0.05。IFI44L 家族联系狼疮血液和克罗恩病回肠的 B、T 细胞，回肠整体髓系效应在匹配深度后减弱。狼疮和脓毒症血液中，CDKN1C⁺ 非经典单核细胞的 C1QB、C1QC 和 S100A8 同向升高。",
    ],
    [
        "F3",
        "跨病 IFI44L 共变与狼疮 CXCL8 共变呈现不同模式",
        "4,392 个可跨病检验的谱系程序对中，51 对在至少两个病种和两个来源组中同向，BH q < 0.05。IFI44L 在 B、T、NK、树突状及单核巨噬细胞之间的 10 对关联均通过检验。狼疮及脓毒症中，髓系、NK 和树突状细胞 IFI44L 与 T 细胞 TOP2A 正相关，控制 T 细胞自身 IFI44L 后正相关均减弱。狼疮血液中 CXCL8 家族均值变化不显著，但髓系与 T 细胞的偏相关由 0.007 升至 0.777，q = 2.52 × 10⁻¹⁰。五谱系完整供者中，CXCL8 平均协调度增加 0.495，最大共同单批次估计为 0.101，区间跨零。该差异限于此队列。在组成和表达逐人配对的 9 个来源共 443 名供者中，校正 IFIT1⁺ 单核及 T 细胞比例并移除两亚群后，髓系与 T 细胞的 IFI44L 偏相关中位数为 0.56，跨来源 q = 0.000195。仅校正比例使狼疮项目 106 人子集的相关从 0.713 降至 0.105，而克罗恩病血液 94 人中仍为 0.773。",
    ],
    [
        "S2",
        "五类细胞在单细胞和单核测量中保留谱系身份",
        "在 91 个来源组中比较 5 个谱系的表达特征，60 个指定标记中有 53 个在两种技术中均相对其他谱系富集，联合检验 BH q < 0.05。两种技术共同覆盖的 22 个谱系与组织组合中，所属谱系标记的中位富集均为正。细胞与细胞核的标记强度仍随谱系变化。",
    ],
    [
        "S3",
        "跨来源程序共变与 T 细胞亚群定位",
        "原始、排除目标来源及排除目标疾病后的三次基因投票分析中，有 26 对谱系程序在三次检验中均同向且 q < 0.05，其中包括全部 10 对免疫细胞 IFI44L 关联和内皮与血管壁细胞的 CXCL8 关联。剔除狼疮相关来源并重建家族后，狼疮 GZMK⁺ CD8 T 细胞的 IFN 评分仍升高 1.15 SD。剔除克罗恩病相关来源后，两个同来源回肠项目中 LEF1⁺ T 细胞分别升高 0.46 和 1.04 SD。狼疮、脓毒症及幼年皮肌炎血液中的 6 项 T 细胞或髓系 IFN 评分与 Spectra 活性的相关为 0.74 至 0.92。",
    ],
    [
        "S4",
        "供者匹配后仍见单核细胞补体升高及上皮程序分离",
        "按性别、年龄、细胞数和计数深度匹配后，CDKN1C⁺ 非经典单核细胞的 C1Q 评分在狼疮 96 对和脓毒症 9 对病例与参照中分别升高 0.99 和 2.04 SD。克罗恩病回肠主队列的 76 对供者中，杯状细胞 PF030 下降 0.89 SD，DUOX 升高 1.16 SD。阿尔茨海默病 196 对供者的小胶质细胞脂质程序升高 0.73 SD。上述效应均通过多重校正。",
    ],
]
put(pd.DataFrame(results, columns=["figure", "title", "summary"]), "results")
print(len(panels), "panels checked")
