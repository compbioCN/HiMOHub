from common import *
from himofig import LINE
from matplotlib.colors import to_rgb
from scipy.ndimage import gaussian_filter

sys.path.insert(0, str(src / "names"))
from ontology import major

names = {k: np.array(v) for k, v in json.loads((frozen / "categories.json").read_text()).items()}
key = read(src / "report/Atlas_subtypes_named_key.tsv")
cm = dict(zip(key.cluster, key.color))


def image(t):
    code, name, W = t
    if code == "global":
        xy = arr("X_umap")
        L = arr("lineage")
        colors = LINE
        levels = names["lineage"]
        c = np.ones(len(L), bool)
    elif code == "modality":
        xy = arr("X_umap")
        L = arr("modality")
        levels = names["modality"]
        colors = {name: "#276D9F" if name == "cell" else "#726BAE"}
        c = L == list(levels).index(name)
    else:
        c = arr("lineage") == list(names["lineage"]).index(name)
        xy = arr("X_umap_within")
        L = arr("cluster")
        levels = names["cluster"]
        colors = cm
    bounds = (
        np.array([xy[c].min(0), xy[c].max(0)])
        if code != "modality"
        else np.array([xy.min(0), xy.max(0)])
    )
    if code == "global":
        bounds = np.array([xy.min(0), xy.max(0)])
    pix = np.rint((xy[c] - bounds[0]) / (bounds[1] - bounds[0]) * (W - 11)).astype("i") + 5
    flat = pix[:, 0] + pix[:, 1] * W
    idx = L[c]
    img = np.zeros((W * W, 4), dtype="f")
    labels = []
    for k in np.unique(idx):
        p = flat[idx == k]
        label = levels[k]
        z = np.bincount(p, minlength=W * W)
        v = np.flatnonzero(z)
        if label not in colors:
            print("COLOR MISSING", label)
            continue
        img[v, :3] += z[v, None] * np.array(to_rgb(colors[label]))
        img[v, 3] += z[v]
        z1 = np.bincount((p % W) * 100 // W + 100 * ((p // W) * 100 // W), minlength=10000).reshape(
            100, 100
        )
        y, xp = np.unravel_index(gaussian_filter(z1.astype(float), 1.4).argmax(), (100, 100))
        labels.append([label, len(p), xp + 0.5, 99.5 - y])
    assert int(img[:, 3].sum(dtype=float)) == len(idx)
    img = gaussian_filter(img.reshape(W, W, 4), (0.84, 0.84, 0))
    alpha = (1 - np.exp(-img[:, :, 3:] * (1.9 if code != "modality" else 0.24))) ** 0.68
    rgb = img[:, :, :3] / np.maximum(img[:, :, 3:], 1e-8) * alpha + 1 - alpha
    np.save("viz/" + name, np.uint8(255 * rgb[::-1].clip(0, 1)))
    write(
        pd.DataFrame(labels, columns=["label", "n", "x", "y"]).sort_values("n", ascending=False),
        "viz/" + name + ".tsv",
    )
    np.save("viz/" + name + "_bounds", bounds)


def qc():
    uids = names["unit"]
    has = np.array(
        [
            bool(json.loads((src / "core/units" / unit / "qc.json").read_text()).get("has_mt"))
            if unit and (src / "core/units" / unit / "qc.json").exists()
            else False
            for unit in uids
        ]
    )[arr("unit")]
    co = names["scale"][arr("scale")[:5]]
    counts = arr("scale") == list(names["scale"]).index("counts")
    h = []
    mt = []
    t = []
    la = []
    code = np.array([major(l) for l in names["label"]])
    lcode = np.array(
        [list(names["lineage"]).index(r) if r in names["lineage"] else -1 for r in code]
    )
    lc = lcode[arr("label")]
    truth = arr("lineage")
    for mo in ["cell", "nucleus"]:
        b = arr("modality") == list(names["modality"]).index(mo)
        for k, lim in [
            ("ng", (2.2, 4.3)),
            ("total", (2.6, 5.7)),
            ("mt", (0, 20.0001)),
            ("subcluster_vote", (0.39, 1.001)),
            ("neighbour_vote", (0, 1.001)),
        ]:
            mask = b.copy()
            if k in ["ng", "total", "mt"]:
                mask &= counts
            if k == "mt":
                mask &= has
            v = arr(k)[mask]
            v = v[np.isfinite(v) & (v >= 0)]
            if k == "mt":
                v = v * 100
            elif k in ["ng", "total"]:
                v = np.log10(v)
            ct, ed = np.histogram(v, bins=90, range=lim)
            h.extend(
                [mo, k, x, n, len(v), np.median(v) if i == 0 else ""]
                for i, (x, n) in enumerate(zip((ed[1:] + ed[:-1]) / 2, ct))
            )
        mt.append([mo, int(b.sum()), int((b & counts).sum()), int((b & counts & has).sum())])
        valid = b & (lc >= 0) & (lc != list(names["lineage"]).index("Other"))
        for j in np.unique(lc[valid]):
            sel = valid & (lc == j)
            la.append([mo, names["lineage"][j], sel.sum(), (truth[sel] == j).sum()])
        for k in ["reference_class", "tissue", "lineage", "project", "block"]:
            for j, n in enumerate(np.bincount(arr(k)[b])):
                if n:
                    t.append([mo, k, names[k][j], n])
    for var, cols, nm in [
        (h, "technology measure x n denom med", "quality"),
        (mt, "technology all counts mt", "mito"),
        (la, "technology type n agree", "labels"),
        (t, "technology key label n", "counts"),
    ]:
        write(pd.DataFrame(var, columns=cols.split()), "viz/" + nm + ".tsv")
    r = read(src / "report/GSE118257_mt_review.tsv.gz")
    o = []
    for uid, a in r.groupby("unit"):
        ii = np.where(arr("unit") == list(uids).index(uid))[0]
        si = arr("source_index")[ii]
        z = a[a.source_index.astype(int).isin(si)]
        o.append(z)
    write(pd.concat(o), "viz/mito_review.tsv.gz")


if __name__ == "__main__":
    Path("viz").mkdir(exist_ok=True)
    with get_context("fork").Pool(7) as pool:
        fut = pool.map_async(
            image,
            [("global", "global", 2500), ("modality", "cell", 1250), ("modality", "nucleus", 1250)]
            + [("local", k, 1250) for k in ["MonoMac", "T", "Epithelial", "Microglia"]],
        )
        qc()
        fut.get()
