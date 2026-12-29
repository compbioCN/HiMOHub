from plots import *
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import pdist
from pathlib import Path

root = D.parents[1]
F = D.parent


def t(n):
    return pd.read_table(F / (n + ".tsv"))


def write(d, n):
    d.to_csv(O / (n + ".tsv"), sep="\t", index=False, float_format="%.10g")


def generate():
    a = pd.read_table(root / "response_endotypes/modules28/public/Module28_atlas.tsv").set_index(
        "program"
    )
    b = t("blood/public/conjunction").set_index("program")
    s = t("spatial/Replication").query("kind=='Within' and model=='Adjusted'").set_index("a")
    r = t("origin/reversal").query("eligible")
    h = t("origin/replication")
    d = a[
        [
            "signature",
            "program_name",
            "representatives",
            "branch",
            "tissue_q",
            "coordination",
            "test_q",
        ]
    ].copy()
    d["screened_orderings"] = r.groupby("program").size()
    d["reversals"] = r.groupby("program").q_rev.apply(lambda u: sum(u < 0.05))
    d["tested_in_pairs"] = h.groupby("program").size()
    d["matched_reversals"] = (
        h.assign(passed=h.same_order & h.q_rep_two_sided.lt(0.05)).groupby("program").passed.sum()
    )
    d["spatial_q2"] = s.q2
    d["blood_criteria"] = b.n_assessed
    d["gut_blood_joint_q"] = b.q_conjunction.where(b.n_assessed == 7)
    d["coord_q"] = a.test_q.where(a.coordination != "Not tested")
    d["genes"] = a.genes
    assert d.index.is_unique and set(d.index) == set(b.index)
    d["bias_partners"] = [
        " | ".join([j if k == i else i for i, j in pairs if k in (i, j)]) for k in d.index
    ]
    v = t("origin/cluster_coverage")
    assert len(v) == 85 * 258 and not v.duplicated(["program", "cluster"]).any()
    ii = ["program", "lineage"]
    obs = {}
    for keyname in ["cell", "nucleus"]:
        v[keyname + "_sum"] = v[keyname + "_measured"] * v[keyname + "_mean"]
    w = v.groupby(ii).sum(numeric_only=True)
    den = w.cell_measured + w.nucleus_measured
    y = pd.DataFrame(
        {
            "sc_measured": w.cell_measured,
            "sn_measured": w.nucleus_measured,
            "sc_mean": w.cell_sum / w.cell_measured,
            "sn_mean": w.nucleus_sum / w.nucleus_measured,
            "mean": (w.cell_sum + w.nucleus_sum) / den,
        }
    )
    col = "T B Plasma NK ILC MonoMac DC Neutrophil Eosinophil Basophil Mast HSPC Platelet Erythroid Endothelial Mural Fibroblast Stellate Adipocyte Chondrocyte Odontoblast Epithelial Mesothelial Melanocyte Cholangiocyte Hepatocyte Cardiomyocyte Microglia Astrocyte Oligodendrocyte OPC Glia Neuron".split()
    mat = y["mean"].unstack().reindex(index=d.index, columns=col)
    assert len(set(col)) == 33 and set(y.index.get_level_values(1)) == set(col)
    z = mat.rank(1, pct=True)
    y["rank"] = z.stack().reindex(y.index)
    order = leaves_list(
        linkage(pdist(z.fillna(0.5), "euclidean"), method="average", optimal_ordering=True)
    )
    d = d.iloc[order].copy()
    d = d.reset_index()
    d.insert(0, "row", np.arange(1, 86))
    cols = ["tissue_q", "coord_q", "reversals", "spatial_q2", "gut_blood_joint_q"]
    vals = d[cols].to_numpy()
    vals[:, 2] = np.where(np.isnan(vals[:, 2]), np.nan, np.where(vals[:, 2] > 0, 0, 1))
    mask = vals < 0.05
    print(mask.sum(0), d.program[mask[:, 1] & mask[:, 3] & mask[:, 4]].tolist())
    assert list(mask.sum(0)) == [11, 15, 15, 7, 5]
    write(d, "atlas85")
    write(y.reset_index(), "atlas_lineage")
    cn = [
        "T cells",
        "B cells",
        "Plasma",
        "NK",
        "ILC",
        "Mono/Mφ",
        "DC",
        "Neutrophils",
        "Eosinophils",
        "Basophils",
        "Mast",
        "HSPC",
        "Platelets",
        "Erythroid",
        "Endothelial",
        "Mural",
        "Fibroblasts",
        "Stellate",
        "Adipocytes",
        "Chondrocytes",
        "Odontoblasts",
        "Epithelial",
        "Mesothelial",
        "Melanocytes",
        "Cholangiocytes",
        "Hepatocytes",
        "Cardiomyocytes",
        "Microglia",
        "Astrocytes",
        "Oligodendrocytes",
        "OPC",
        "Glia",
        "Neurons",
    ]
    charts = []
    for j, ids in enumerate([np.arange(43), np.arange(43, 85)]):
        page(228)
        tag(3, 5, "AB"[j])
        text(23, 5, "Programs", 10, True)
        text(92, 5, "Relative expression across 33 cell types", 10, True)
        text(165, 5, "Evidence", 10, True)
        pal = LinearSegmentedColormap.from_list("rank", ["#FBFBFF", "#D6E7F3", lt, blue, "#2D2764"])
        a = ax(35, 39, 116, len(ids) * 4.01)
        fields = d.program[ids]
        m = z.loc[fields].values
        grid(a, m, np.ones_like(m), [0, 1], pal)
        for p in a.patches:
            p.set_linewidth(0.15)
        a.set_yticks(range(len(ids)), fields)
        a.xaxis.tick_top()
        a.set_xticks(range(33), cn, rotation=62, ha="left", rotation_mode="anchor")
        a.tick_params(axis="x", pad=1)
        for v0 in [13.5, 20.5, 26.5]:
            a.axvline(v0, color="white", lw=1.4)
        b0 = ax(154, 39, 22, len(ids) * 4.01)
        b0.set(xlim=(-0.5, 4.5), ylim=(len(ids) - 0.5, -0.5))
        b0.set_yticks([])
        b0.xaxis.tick_top()
        b0.set_xticks(
            range(5),
            ["Bulk", "Coordination", "Reversal", "Spatial", "Gut vs blood"],
            rotation=71,
            ha="left",
            rotation_mode="anchor",
        )
        b0.spines[:].set_visible(False)
        b0.tick_params(length=0)
        for i, t0 in enumerate(ids):
            if i % 2 == 0:
                b0.axhspan(i - 0.5, i + 0.5, color="#F4F6F9", zorder=-5)
            for k, cl in enumerate([red, teal, purple, blue, gold]):
                if np.isnan(vals[t0, k]):
                    continue
                b0.scatter(
                    k,
                    i,
                    s=36 if mask[t0, k] else 12,
                    facecolor=cl if mask[t0, k] else "white",
                    edgecolors=cl if mask[t0, k] else "#748293",
                    lw=0.65,
                )
        text(6, 218, "Within-program percentile", ha="left")
        key(49, 217, 36, (0, 100), pal, [0, 50, 100])
        text(95, 218, "●  Supported     ○  Tested     Blank  Unavailable", ha="left")
        end("Program_map_" + "AB"[j])
        charts.append(O / ("Program_map_" + "AB"[j] + ".pdf"))
    doc = fitz.open()
    p = doc.new_page(width=364 * 72 / 25.4, height=228 * 72 / 25.4)
    for j, k in enumerate(charts):
        with fitz.open(k) as pdf:
            p.show_pdf_page(
                fitz.Rect(j * p.rect.width / 2, 0, (j + 1) * p.rect.width / 2, p.rect.height),
                pdf,
                0,
            )
    doc.save(O / "Program_map_85.pdf", garbage=4, deflate=True)


if __name__ == "__main__":
    generate()
