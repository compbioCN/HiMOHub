from textcounts import *


def ms():
    a = Data("118257", True)
    x, bar, genes = dense("7357eb", "\t")
    r = list(read("0f2097", header=True))
    assert len(r) == len(bar) == len(set(row[0] for row in r))
    idx = {row[0]: row for row in r}
    r = [idx[b] for b in bar]
    attr = {}
    d = []
    t = []
    mm = {
        "COPs": "OPC",
        "OPCs": "OPC",
        "ImOlGs": "Oligodendrocyte",
        "Pericytes": "Mural",
        "Vasc_smooth_muscle": "Mural",
        "Macrophages": "MonoMac",
        "Immune_cells": "Other",
        "Microglia_Macrophages": "Myeloid_mixed",
    }
    for row in r:
        b, genes0, sam, condition, lesion, cluster, label = row
        don = sam.split("_")[0]
        assert (don.startswith("MS")) == (condition == "MS")
        if don in attr:
            assert attr[don]["label"] == condition
        attr[don] = dict(label=condition)
        d.append(don)
        t.append(label)
        for prefix, val in [
            ("Oligo", "Oligodendrocyte"),
            ("Neuron", "Neuron"),
            ("Astrocytes", "Astrocyte"),
            ("Endothelial", "Endothelial"),
        ]:
            if label.startswith(prefix):
                mm[label] = val
    assert collections.Counter(i["label"] for i in attr.values()) == {"MS": 4, "Ctrl": 5}
    author = np.array([int(i[1]) for i in r])
    q = np.diff(x.indptr)
    corr = np.corrcoef(author, q)[0, 1]
    assert (q <= author).all() and corr > 0.999
    tab(
        here / "MS_feature_audit.tsv",
        [
            dict(
                n_barcode_matched=len(q),
                counts_exact=int(sum(q == author)),
                counts_lower=int(sum(q < author)),
                median_gap=np.median(author - q),
                pearson=corr,
                action="use matrix coverage; mitochondrial features absent",
            )
        ],
    )
    a.add(
        "7357eb", ["0f2097"], x, [(v, v) for v in genes], d, attr, t, mm, "all white matter sites"
    )
    a.save(
        "MS_white",
        "04.01",
        "progressive multiple sclerosis",
        "brain white matter",
        "primary data; pool all regions by subject; no MT genes available",
        "none",
        "MS",
        "Ctrl",
    )


def vat():
    a = Data("342773", True)
    r = list(read("7d384a", header=True))
    bar = vec("1c722b")
    assert len(set(bar)) == len(r) == len(bar)
    idx = {row[0]: row for row in r}
    r = [idx[b] for b in bar]
    attrs = {}
    d = []
    for b, don, sex, z, w in r:
        info = dict(label=re.sub(r"\d+$", "", don), sex=sex)
        if don in attrs:
            assert attrs[don] == info
        d.append(don)
        attrs[don] = info
    print(collections.Counter(i["label"] for i in attrs.values()))
    a.add(
        "4e2560",
        ["1c722b", "694a43", "7d384a"],
        mtx("4e2560"),
        parse_features("694a43"),
        d,
        attrs,
        ["whole VAT"] * len(r),
        {"whole VAT": "All_captured"},
        "all channels",
        obs=([v[3] for v in r], [v[4] for v in r]),
    )
    for job, dx, lab, case in [
        ("Obese_VAT", "05.04", "obesity", "OB"),
        ("ObeseDM_VAT", "05.03", "obesity with diabetes", "OB_DM"),
    ]:
        a.save(
            job,
            dx,
            lab,
            "visceral adipose tissue",
            "donor ID from author deconvolution; capture channel nested in diagnosis; no inference",
            "none",
            case,
            "Lean",
            "descriptive",
        )


if __name__ == "__main__":
    for task in sys.argv[1:]:
        {"ms": ms, "vat": vat}[task]()
