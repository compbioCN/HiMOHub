from source import *
from scipy.stats import false_discovery_control

for i, p, n in (
    (8, "Submission/Extended_Data/EDFig1.pdf", 5),
    (19, "Submission/Supplementary_Figures/SupFig2.pdf", 7),
):
    x = xs(i, 6 if i == 8 else 5)
    for _, z in x.groupby("family"):
        np.testing.assert_allclose(false_discovery_control(z.pval.astype(float)), z.q.astype(float))
    print(i, x.panel.tolist(), x.q.tolist())
    d = fitz.open(W / p)
    pg = d[0]
    s = d.xref_stream(3)

    def extract(doc):
        page = doc[0]
        return [
            dict(
                t="".join(chr(c[0]) for c in span["chars"]),
                origin=span["chars"][0][2],
                size=span["size"],
                box=span["bbox"],
            )
            for span in page.get_texttrace()
            if span["chars"]
        ]

    original = extract(d)
    pts = [v for v in original if "P <" in v["t"] or "P =" in v["t"]]
    assert len(pts) == n
    for a, b in zip(pts, x.q.astype(float)):
        assert (" < 0.001" if b < 0.001 else f" = {b:.3f}") in a["t"]
    arr = []

    def clear(m):
        k = m[0]
        tok = b"".join(re.findall(b"\\(\x00(.)\\)", k))
        if b"P <" in tok or b"P =" in tok:
            arr.append(tok)
            return b""
        return k

    b = re.sub(rb"BT\s[^\x00]*?\[.*?\]\s*TJ\s*ET", clear, s, flags=re.S)
    print("removed", arr)
    assert len(arr) == n
    d.update_stream(3, b)
    tw = fitz.TextWriter(pg.rect)
    ft = fitz.Font(fontfile=os.path.join(os.environ["ARIAL_DIR"], "ARIAL.TTF"))
    for el in pts:
        tw.append(
            el["origin"],
            el["t"].replace("P ", "q ").replace("-", "−"),
            fontsize=el["size"],
            font=ft,
        )
    tw.write_text(pg, color=(0, 0, 0))
    d.subset_fonts(fallback=True)
    dest = Path(p).name
    d.save(dest, garbage=4, deflate=True)
    new = fitz.open(dest)
    from collections import Counter

    a = Counter(
        "".join(
            u["t"].replace("P <", "q <").replace("P =", "q =").replace("−", "-") for u in original
        )
    )
    b = Counter("".join(u["t"].replace(chr(160), " ").replace("−", "-") for u in extract(new)))
    print(a - b, b - a)
    assert Counter(
        "".join(
            u["t"].replace("P <", "q <").replace("P =", "q =").replace("−", "-") for u in original
        )
    ) == Counter("".join(u["t"].replace(chr(160), " ").replace("−", "-") for u in extract(new)))
    assert all("Arial" in ff[3] and new.extract_font(ff[0])[-1] for ff in new[0].get_fonts())

    def img(doc):
        pm = doc[0].get_pixmap(matrix=fitz.Matrix(2, 2))
        return np.array(pm.samples_mv).reshape(pm.height, pm.width, 3)

    delta = (img(fitz.open(W / p)) != img(new)).any(axis=-1)
    for el in pts:
        a, y, b, z = [int(2 * dim) for dim in el["box"]]
        delta[y - 6 : z + 6, a - 6 : b + 6] = False
    assert not delta.any(), delta.sum()
    new[0].get_pixmap(
        clip=fitz.Rect(10, 239 if i == 8 else 536, 518, 262 if i == 8 else 560),
        matrix=fitz.Matrix(2, 2),
    ).save(dest + ".png")
    print("verified", dest)
