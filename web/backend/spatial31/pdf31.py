"""High-resolution section summaries. Full-coordinate maps with vector Arial legends."""
import os
from service_sp31 import *
import fitz, traceback, multiprocessing as mp, math
from PIL import Image, ImageDraw, ImageColor

F = Path(os.environ["HIMOHUB_ARIAL_DIR"])
regular = str(F / "ARIAL.TTF")
bold = str(F / "ARIALBD.TTF")
assert "Arial" in fitz.Font(fontfile=regular).name and "Bold" in fitz.Font(fontfile=bold).name
pal = [
    "#1373b5",
    "#ed9a30",
    "#119d8f",
    "#ae508a",
    "#e05e5b",
    "#4e5096",
    "#65a340",
    "#754c39",
    "#788fc2",
    "#e8bd42",
    "#43aebe",
    "#8640be",
]
rgb = lambda c: tuple(v / 255 for v in ImageColor.getrgb(c))
steps = ["#eaf2f8", "#a1d4df", "#29a5a9", "#1365aa", "#302471"]
grad = np.stack(
    [
        np.interp(np.linspace(0, 4, 253), np.arange(5), x)
        for x in np.asarray([ImageColor.getrgb(a) for a in steps]).T
    ],
    axis=1,
).astype("u1")


def work(k):
    p = D / k
    s = S / k
    m = read(p / "manifest.json")
    if (p / "section.pdf").exists():
        return
    a = read(s / "result.json")
    with np.load(s / "map.npz") as z:
        xy = z["display"]
        depth = z["depth"]
        rich = z["richness"]
        mt = z["mt"]
    assoc = read(s / "association.json")["atlas"]
    W = np.load(s / "weights.npy")
    lab = W.argmax(1)
    lab[W.sum(1) == 0] = -1
    domain = np.load(s / "domains.npy")
    with np.load(s / "svg.npz") as z:
        gene = int(z["index"][0])
    sig = np.log1p(old.val(s, len(depth), gene) * 1e4 / depth)
    O, I, _ = tracks(p, m, "family", 0)
    xy = xy - xy.min(0)
    scale = 1870 / max(xy.max(), 0.001)
    pos = (xy * scale + 960 - xy.max(0) * scale * 0.5).round().astype("i4")
    radius = max(
        1, min(23, round(0.42 * scale) if a["grid"] != "knn" else round(460 / np.sqrt(len(pos))))
    )
    layers = [("Counts", depth, None), ("Detected genes", rich, None)]
    if a["mt"]:
        layers.append(("Mitochondrial RNA (%)", mt, None))
    layers += [
        ("Spatial domain", domain, ["Domain " + str(i + 1) for i in range(domain.max() + 1)]),
        ("Top reference weight", lab, assoc["names"]),
        ("Spatial RNA  /  " + str(np.load(s / "genes.npy")[gene]), sig, None),
        ("Outgoing contact sum", O, None),
        ("Incoming contact sum", I, None),
    ]
    doc = fitz.open()
    for title, values, legend in layers:
        page = doc.new_page(width=690, height=530)
        page.insert_font(fontname="Arial", fontfile=regular)
        page.insert_font(fontname="ArialBold", fontfile=bold)

        def txt(x, y, text, sz=12, b=False):
            page.insert_text((x, y), str(text), fontname="ArialBold" if b else "Arial", fontsize=sz)

        txt(22, 29, title, 15, True)
        txt(485, 29, k, 13, True)
        txt(485, 56, a["tissue"] + "  /  " + a["platform"], 11)
        txt(485, 75, format(m["n"], ",") + " " + a["unit"])
        canvas = Image.new("P", (1920, 1920), 255)
        colors = [255, 255, 255] * 256
        if not legend:
            positive = values[values > 0]
            cap = float(np.quantile(positive, 0.98)) if len(positive) else 1
            q = (252 * np.clip(values / cap, 0, 1)).round().astype("u1")
            colors[:759] = grad.ravel().tolist()
            for i in range(100):
                t = int(i * 2.52)
                page.draw_rect(
                    (485, 126 + i * 2, 501, 128 + i * 2),
                    color=None,
                    fill=tuple((grad[252 - t] / 255).tolist()),
                )
            txt(510, 133, ">= " + format(cap, ".4g"))
            txt(510, 232, format(cap * 0.5, ".4g"))
            txt(510, 326, "0")
        else:
            q = values.astype("i4")
            q[q < 0] = 254
            colors[762:765] = [221, 227, 232]
            for j, name in enumerate(legend):
                colors[j * 3 : j * 3 + 3] = ImageColor.getrgb(pal[j % len(pal)])
                page.draw_rect(
                    (485, 117 + j * 25, 497, 129 + j * 25), color=None, fill=rgb(pal[j % len(pal)])
                )
                txt(504, 128, name, 11)
        canvas.putpalette(colors)
        draw = ImageDraw.Draw(canvas)
        if radius == 1:
            z = np.asarray(canvas).copy()
            x, y = pos.T
            z[y, x] = q
            z[y, x + 1] = q
            z[y + 1, x] = q
            z[y + 1, x + 1] = q
            canvas = Image.fromarray(z)
            canvas.putpalette(colors)
        else:
            for (x, y), v in zip(pos.tolist(), q.tolist()):
                draw.ellipse((x - radius, y - radius, x + radius, y + radius), int(v))
        buf = io.BytesIO()
        canvas.save(buf, format="PNG", compress_level=1)
        page.insert_image((10, 46, 470, 506), stream=buf.getvalue())
    doc.subset_fonts()
    doc.save(p / "section.tmp", garbage=3, deflate=True)
    doc.close()
    (p / "section.tmp").replace(p / "section.pdf")
    with fitz.open(p / "section.pdf") as z:
        assert len(z) == len(layers)
        assert all("Arial" in f[3] for f in z[0].get_fonts())
    print(k, len(layers), flush=True)


def task(k):
    try:
        work(k)
    except Exception:
        print("FAILED", k, flush=True)
        traceback.print_exc()


if __name__ == "__main__":
    install()
    with mp.get_context("fork").Pool(11) as pool:
        pool.map(task, sorted(old.META, key=lambda k: -old.META[k]["n"]), chunksize=1)
