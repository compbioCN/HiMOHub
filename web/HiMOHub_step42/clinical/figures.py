"""Render the study composition plate plus the corresponding numerical table for download."""
import os
from groups42 import *
from PIL import Image, ImageDraw, ImageFont
import functools, math, itertools, concurrent.futures, io, textwrap
from differential import service as de

A = D / "archivebar"
A.mkdir(exist_ok=True)
C = de.getdata()
extra = json.loads((D / "clinical/additional.json").read_text())
for p in extra["projects"]:
    C["projects"][str(p["id"])].update(p)
C["abundance"].update(extra["abundance"])
meta = json.loads((OUT / "registry.json").read_text())


@functools.lru_cache(None)
def face(n=34, bold=False):
    f = ImageFont.truetype(
        os.path.join(os.environ["HIMOHUB_ARIAL_DIR"], "ARIAL") + ("BD" if bold else "") + ".TTF",
        n,
        layout_engine=ImageFont.Layout.BASIC,
    )
    assert f.getname() == ("Arial", "Bold" if bold else "Regular")
    return f


def scale(labels):
    colors = {
        "control": "#276D9F",
        "normal": "#276D9F",
        "case": "#E05F48",
        "study control": "#276D9F",
        "healthy": "#276D9F",
        "healthy control": "#276D9F",
        "reference": "#276D9F",
        "disease": "#E05F48",
        "inflamed": "#E05F48",
    }
    lab = [colors.get(k.lower()) for k in labels]
    order = iter(
        q
        for q in ["#726BAE", "#60A897", "#EA945A", "#276D9F", "#E05F48", "#86A667"]
        if q not in lab
    )
    return [q or next(order) for q in lab]


def make(i):
    p = C["projects"][str(i)]
    s = meta[i]
    split = s["default"]
    m = s["fields"][split]
    labels = m["labels"]
    typ = m["title"]
    actors = [r["label"] for r in sc.info(i)["fields"]["lineage"]]
    with np.load(OUT / f"{i}.npz") as a:
        c = a[split + "__lineage"].T
        v = 100 * c / np.array(m["totals"])[None, :]
    order = np.argsort(-c.sum(1))
    order = order[c.sum(1)[order] > 0]
    cat = [actors[j] for j in order]
    mat = v[order]
    formal = next((q for q in p["contrasts"] if q["prop_n"]), None)
    with (A / f"{i}.tsv").open("w") as f:
        t = csv.writer(f, delimiter="\t")
        if formal:
            rows = [r for r in C["abundance"][formal["key"]] if r["level"] == "class"]
            assert rows
            cat = [r["label"] for r in rows]
            labels = [formal["case"], formal["ref"]]
            mat = np.array([[r["case_mean"], r["ref_mean"]] for r in rows])
            typ = formal["title"]
            if s["verified"] and labels[1] == "Study controls":
                labels[1] = "Healthy controls"
                typ = typ.replace("Study controls", labels[1])
            t.writerow(["comparison", "case", "ref", *rows[0]])
            for r in rows:
                t.writerow([formal["key"], *labels, *[r[x] for x in rows[0]]])
        else:
            t.writerow(
                [
                    "field",
                    "group",
                    "cell_type",
                    "profiles",
                    "group_total",
                    "percent",
                    "omitted",
                    "source",
                ]
            )
            for j in order:
                for k, label in enumerate(labels):
                    t.writerow(
                        [
                            typ,
                            label,
                            actors[j],
                            c[j, k],
                            m["totals"][k],
                            v[j, k],
                            m["omitted"],
                            m["source"],
                        ]
                    )
    heat = len(labels) > 5
    nlabels = len(labels)
    num = len(cat)
    left = max(max(face().getlength(w) for w in cat) + 70, 425)
    top = 265
    step = 72 if heat else nlabels * 43 + 34
    width = 2600
    bottom = top + step * num
    if not heat:
        legend = [
            f"{l} (n = {n:,})"
            for l, n in zip(labels, [formal["n_case"], formal["n_ref"]] if formal else m["totals"])
        ]
        lg = []
        x = 42
        y = 136
        for l in legend:
            ll = face(36).getlength(l)
            if x + ll + 80 > width - 40:
                x = 42
                y += 57
            lg.append((x, y, l))
            x += ll + 115
        top = y + 112
        bottom = top + step * num
    else:
        top = 295
        bottom = top + step * num
    ncol = 2 if max(map(len, labels)) < 60 else 1
    h = max(1250, bottom + 70 + (math.ceil(len(labels) / ncol) * 51 if heat else 0))
    img = Image.new("RGB", (width, h), "white")
    d = ImageDraw.Draw(img)

    def txt(x, y, z, n=34, b=False, a="lm"):
        assert (
            d.textbbox((x, y), str(z), font=face(n, b), anchor=a)[0] >= 0
            and d.textbbox((x, y), str(z), font=face(n, b), anchor=a)[2] <= width
        ), (i, z, x)
        d.text((x, y), str(z), fill="black", font=face(n, b), anchor=a)

    def line(x, y, u, v):
        d.line((x, y, u, v), fill="#D6E0E8", width=2)

    txt(42, 55, "Mean donor proportion (%)" if formal else "Profile share (%)", 46, True)
    txt(width - 50, 55, typ, 38, True, "rm")
    line(40, 93, width - 40, 93)
    vmax = max(0.01, mat.max())
    if heat:
        w = (width - left - 50) / nlabels
        for q in range(420):
            color = lambda t: tuple(int(255 - (255 - x) * t) for x in [39, 109, 159])
            d.line((110 + q, 128, 110 + q, 158), fill=color(q / 419))
        txt(48, 145, "0")
        txt(556, 145, f"{vmax:.2f}%")
        for k, l in enumerate(labels):
            txt(left + (k + 0.5) * w, top - 38, k + 1, 34, True, "mm")
            txt(42 + k % ncol * 1260, bottom + 56 + k // ncol * 51, str(k + 1) + ". " + l, 32)
        for j, name in enumerate(cat):
            y = top + step * j
            txt(left - 26, y + step * 0.5, name, 34, False, "rm")
            for k, vv in enumerate(mat[j]):
                x = left + w * k
                d.rectangle((x, y, x + w - 3, y + step - 3), fill=color(vv / vmax))
    else:
        cols = ["#E05F48", "#276D9F"] if formal else scale(labels)
        for k, (x, y, l) in enumerate(lg):
            d.rectangle((x, y - 16, x + 32, y + 16), fill=cols[k])
            txt(x + 50, y, l, 36)
        right = width - (640 if formal else 240)
        if formal:
            txt(width - 278, top - 43, "Δ (pp)", 34, True, "rm")
            txt(width - 50, top - 43, "BH q", 34, True, "rm")
        for j in range(5):
            x = left + (right - left) * j / 4
            line(x, top - 7, x, bottom)
            txt(x, top - 43, f"{vmax * j / 4:.3g}", 34, False, "mm")
        for j, l in enumerate(cat):
            y = top + step * j
            txt(left - 25, y + step / 2, l, 34, False, "rm")
            if formal:
                r = rows[j]
                txt(width - 278, y + step / 2, f"{r['effect']:+.2f}", 34, False, "rm")
                txt(
                    width - 50,
                    y + step / 2,
                    f"{r['q']:.3g}" if r["q"] else "<1e−300",
                    34,
                    r["q"] < 0.05,
                    "rm",
                )
            for k, num in enumerate(mat[j]):
                u = y + 21 + 43 * k
                end = left + num / vmax * (right - left)
                if num > 0:
                    d.rectangle((left, u, end, u + 32), fill=cols[k])
                txt(end + 18, u + 16, f"{num:.2f}" if num >= 0.01 or not num else f"{num:.1e}", 31)
            line(44, y + step, width - 42, y + step)
        if len(labels) == 1 and not formal:
            assert split == "all", i
    img.crop((0, 0, width, min(h, bottom + 56 if not heat else h))).save(
        A / f"{i}.png", dpi=(240, 240), compress_level=2
    )
    return i, formal["key"] if formal else split, typ, len(labels), len(cat)


if __name__ == "__main__":
    with concurrent.futures.ProcessPoolExecutor(4) as pool:
        future = [pool.submit(make, i) for i in range(260)]
        with (A / "index.tsv").open("w") as file:
            t = csv.writer(file, delimiter="\t")
            t.writerow(("id", "key", "group", "columns", "populations"))
            for i, x in enumerate(future):
                try:
                    t.writerow(x.result())
                except Exception as e:
                    print(i, repr(e))
    assert len(list(A.glob("*.png"))) == 260
