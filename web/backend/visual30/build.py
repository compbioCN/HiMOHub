import os
import os, sys, json, csv, time, math, io, zipfile, colorsys, ctypes as ct, hashlib, traceback, random
from pathlib import Path
from multiprocessing import get_context
from functools import lru_cache
import numpy as np
from PIL import Image, ImageDraw, ImageFont, ImageColor

H = Path(__file__).resolve().parent
W = H.parent
P = W.parent / "cellular_landscape"
sys.path.insert(0, str(P))
from perstudy import service as sc
from legends import legend, subtype_colors

scal = subtype_colors(sc)
wk = W / "sc30"
os.umask(0o077)
fontroot = Path(os.environ["HIMOHUB_ARIAL_DIR"])


@lru_cache(None)
def font(size=31, bold=False):
    return ImageFont.truetype(
        str(fontroot / ("ARIALBD.TTF" if bold else "ARIAL.TTF")),
        size,
        layout_engine=ImageFont.Layout.BASIC,
    )


assert font().getname() == ("Arial", "Regular") and font(42, True).getname() == ("Arial", "Bold")
PAL = [
    "#C7AED5",
    "#8AB6D6",
    "#E05F48",
    "#A064B3",
    "#EA945A",
    "#60A897",
    "#726BAE",
    "#F5BC6E",
    "#4C70A2",
    "#86A667",
    "#ACD48A",
    "#65BCCD",
    "#B25235",
    "#467C76",
    "#A36A8E",
    "#275080",
]
TITLES = dict(
    lineage="Cell type",
    subtype="Cell subtype",
    local="Leiden cluster",
    tissue="Tissue",
    modality="Assay",
    disease="Diagnosis",
    arm="Study group",
    treatment="Treatment",
    inflammation="Inflammation",
    sex="Sex",
    sample="Sample",
    donor="Donor",
    unit="Source unit",
    reference="Reference group",
)
colors = {
    "cell": "#428E82",
    "nucleus": "#745BB0",
    "case": "#DF6046",
    "control": "#286EA0",
    "Pre": "#8AB6D6",
    "Post": "#E05F48",
    "Female": "#A064B3",
    "Male": "#4C70A2",
    "Not linked": "#C5D1DE",
    "Not reported": "#C5D1DE",
    "Not classified": "#C5D1DE",
    "Not assigned": "#C5D1DE",
    "inflamed": "#E05F48",
    "uninflamed": "#8AB6D6",
}
other = {
    "cell": "Single cell",
    "nucleus": "Single nucleus",
    "unassigned": "Not reported",
    "case": "Case",
    "control": "Control",
}
W0 = 2450
H0 = 1590
PW = 1410
PH = 1360
lib = ct.CDLL(str(H / "plot.so")).points
lib.argtypes = [ct.c_int] * 4 + [ct.c_void_p] * 4
lib.restype = None


def txt(d, x, y, text, size=31, bold=False, anchor="lm"):
    d.text((x, y), str(text), font=font(size, bold), anchor=anchor, fill="#000000")


@lru_cache(40000)
def small(s, l):
    if font().getlength(s) <= l:
        return s
    n = int(len(s) * l / font().getlength(s))
    while n > 2 and font().getlength(s[:n] + "…") > l:
        n -= 1
    return s[:n] + "…"


def base(title, meta, size=(W0, H0)):
    img = Image.new("RGB", size, "white")
    d = ImageDraw.Draw(img)
    txt(d, 48, 63, title, 47, True)
    txt(d, size[0] - 50, 63, meta, 34, True, "rm")
    d.line((48, 114, size[0] - 50, 114), "#417894", width=3)
    return img, d


def png(z, name, img):
    b = io.BytesIO()
    img.save(b, format="PNG", compress_level=1, dpi=(240, 240))
    v = b.getvalue()
    with Image.open(io.BytesIO(v)) as r:
        assert r.size == img.size and min(r.size) > 1000 and r.info["dpi"][0] > 239
        r.verify()
    z.writestr(name, v)


def table(d, fields, order, cap="Profiles"):
    txt(d, 1510, 171, cap, 34, True)
    txt(d, W0 - 216, 171, "n", 33, True, "rm")
    txt(d, W0 - 50, 171, "%", 33, True, "rm")
    y = 240
    for j in order[:23]:
        key, count, color, pct = fields[j]
        d.ellipse((1513, y - 15, 1543, y + 15), fill=color)
        txt(d, 1562, y, small(key, 525))
        txt(d, W0 - 216, y, f"{count:,}", anchor="rm")
        txt(d, W0 - 50, y, "<0.01" if pct < 0.01 else f"{pct:.2f}", anchor="rm")
        y += 56


def shade(j):
    if j < len(PAL):
        return PAL[j]
    return "#%02X%02X%02X" % tuple(
        round(z * 255)
        for z in colorsys.hsv_to_rgb(
            (0.62 + j * 0.61803399) % 1, 0.47 + (j % 3) * 0.115, 0.69 + (j % 5) * 0.069
        )
    )


def work(i):
    st = time.time()
    dst = H / f"{i}.zip"
    tmp = H / f"{i}.tmp"
    if dst.exists() and "--force" not in sys.argv:
        return (i, "skip")
    meta = sc.info(i)
    n = meta["n"]
    folder = sc.path(i)
    with np.load(folder / "layout.npz") as f:
        a = {k: f[k] for k in f.files}
    x, y = a.pop("x"), a.pop("y")
    assert len(x) == n == len(y) and np.isfinite(x).all() and np.isfinite(y).all()
    with np.load(wk / "qc" / f"{i}.npz") as f:
        a["donor"] = f["donor"]
        ref = f["reference"]
    with np.load(wk / "clinical_final" / f"{i}.npz") as f:
        a["sample"] = f["sample"]
        a["sex"] = f["sex"]
    refs = json.loads((wk / "qc/labels.json").read_text())
    labs = ["Not classified"] + [
        t.replace("_", " ").capitalize() for t in refs if t and t != "unassigned"
    ]
    a["reference"] = np.asarray(
        [
            labs.index(t.replace("_", " ").capitalize()) if t and t != "unassigned" else 0
            for t in refs
        ]
    )[ref]
    units = sc._UNITS[i]
    a["unit"] = np.repeat(np.arange(len(units)), [k for _, _, k in units])
    ns = {
        "donor": ["Not linked"]
        + [f"HIM{i:03d}-D{j + 1:05d}" for j in range(int(a["donor"].max()))],
        "sample": ["Not linked"]
        + [f"HIM{i:03d}-S{j + 1:05d}" for j in range(int(a["sample"].max()))],
        "sex": ["Not reported", "Female", "Male"],
        "reference": labs,
        "unit": [f"U{k + 1:04d}" for k in range(len(units))],
    }
    scale = min((PW - 50) / max(1e-5, np.ptp(x)), (PH - 60) / max(1e-5, np.ptp(y)))
    ix = np.random.default_rng(30000 + i).permutation(n)
    xp = np.rint(PW / 2 + scale * (x[ix] - (x.max() + x.min()) / 2)).astype("i4")
    yp = np.rint(PH / 2 - scale * (y[ix] - (y.max() + y.min()) / 2)).astype("i4")
    b = io.StringIO()
    writer = csv.writer(b, delimiter="\t", lineterminator="\n")
    writer.writerow(["project", "field", "label", "profiles", "percent", "color"])
    r = max(1, min(13, round(430 / math.sqrt(n))))
    meta_str = f"{meta['project']}    ·    {n:,} profiles"
    manifest = dict(
        id=i,
        project=meta["project"],
        profiles=n,
        dimensions={},
        dpi=240,
        font="Arial",
        projection="Study-specific UMAP",
    )
    with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_STORED) as z:
        for k, title in TITLES.items():
            v = a[k]
            assert v.size == n and v.min() >= 0
            fields = meta["fields"].get(k, [])
            labels = ns[k] if k in ns else [u["label"] for u in fields]
            vals = np.bincount(v, minlength=len(labels))
            assert vals.sum() == n and len(vals) == len(labels)
            if fields:
                assert [u["n"] for u in fields] == vals.tolist()
            order = [j for j in np.argsort(-vals, kind="stable") if vals[j]]
            if all(
                labels[j] in ("Not linked", "Not reported", "Not classified", "unassigned")
                for j in order
            ):
                continue
            final = {}
            for pos, j in enumerate(order):
                t = labels[j]
                label = other.get(t, t)
                c = fields[j].get("color") if fields else None
                if k == "subtype":
                    c = scal[fields[j]["key"]]
                if k == "treatment" and label == "None":
                    c = "#60A897"
                c = c or colors.get(label) or colors.get(t) or shade(pos)
                final[j] = (label, int(vals[j]), c, 100 * float(vals[j]) / n)
                writer.writerow(
                    [meta["project"], k, label, int(vals[j]), f"{100 * vals[j] / n:.8f}", c]
                )
            manifest["dimensions"][k] = len(order)
            lookup = np.zeros((len(labels), 3), "u1")
            for j in order:
                lookup[j] = ImageColor.getrgb(final[j][2])
            rgb = lookup[v[ix]]
            out = np.full((PH, PW, 3), 255, dtype="u1")
            lib(n, PW, PH, r, xp.ctypes.data, yp.ctypes.data, rgb.ctypes.data, out.ctypes.data)
            img, d = base(title, meta_str)
            img.paste(Image.fromarray(out), (35, 135))
            d.line((56, 1388, 56, 1511, 186, 1511), "black", width=4)
            txt(d, 56, 1545, "UMAP 1")
            txt(d, 43, 1359, "UMAP 2")
            table(d, final, order, title if len(order) <= 23 else f"{title}   1–23 of {len(order)}")
            png(z, "UMAP_" + k + ".png", img)
            if k == "lineage":
                ring, d = base("Cell composition", meta_str)
                start = -90
                for j in order:
                    end = start + 3.6 * final[j][3]
                    d.pieslice((132, 214, 1392, 1474), start, end, fill=final[j][2])
                    start = end
                d.ellipse((381, 463, 1143, 1225), fill="white")
                txt(d, 762, 810, f"{n:,}", 70, True, "mm")
                txt(d, 762, 898, "profiles", 44, False, "mm")
                table(
                    d,
                    final,
                    order,
                    "Cell type" if len(order) <= 23 else "Cell type   1–23 of " + str(len(order)),
                )
                png(z, "composition_ring.png", ring)
                bar, d = base(
                    "Cell composition", meta_str, size=(W0, max(H0, 260 + len(order) * 58))
                )
                step = min(108, (bar.height - 264) / len(order))
                end = 190 + len(order) * step
                maxp = min(100, math.ceil(final[order[0]][3] / 10) * 10)
                for pct in np.linspace(0, maxp, 6):
                    t = 605 + pct * 1520 / maxp
                    d.line((t, 154, t, end), "#d9e6f0", width=2)
                    txt(d, t, end + 36, f"{pct:.0f}%", anchor="mm")
                for pos, j in enumerate(order):
                    label, count, c, pct = final[j]
                    yy = 170 + (pos + 0.5) * step
                    txt(d, 570, yy, label, 31, False, "rm")
                    length = 1520 * pct / maxp
                    d.rectangle(
                        (605, yy - step * 0.285, 605 + max(1, length), yy + step * 0.285), fill=c
                    )
                    txt(d, 625 + length, yy, f"{count:,}")
                png(z, "composition_bar.png", bar)
        pdf = legend(b.getvalue(), manifest, TITLES)
        if pdf:
            z.writestr("legends.pdf", pdf)
        z.writestr("group_counts.tsv", b.getvalue())
        z.writestr("manifest.json", json.dumps(manifest, indent=2))
    with zipfile.ZipFile(tmp) as z:
        assert z.testzip() is None
        assert {
            "UMAP_lineage.png",
            "UMAP_subtype.png",
            "UMAP_local.png",
            "composition_bar.png",
            "composition_ring.png",
            "group_counts.tsv",
            "manifest.json",
        } <= set(z.namelist())
    os.replace(tmp, dst)
    return i, n, len(manifest["dimensions"]), dst.stat().st_size, round(time.time() - st, 2)


def trywork(i):
    try:
        return work(i)
    except Exception:
        return (i, "ERROR", traceback.format_exc())


if __name__ == "__main__":
    if len(sys.argv) > 1 and "--force" not in sys.argv:
        for t in sys.argv[1:]:
            print(trywork(int(t)), flush=True)
    else:
        with get_context("fork").Pool(14) as p:
            for row in p.imap_unordered(trywork, range(260)):
                print(*row, flush=True)
