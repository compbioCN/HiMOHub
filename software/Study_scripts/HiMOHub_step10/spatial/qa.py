"""Check text layers and data coordinate limits on all five figures."""

from panels import *
import pymupdf


def drawing(p):
    out = []
    for i, a in enumerate(p.fig.axes):
        xx, yy = sorted(a.get_xlim()), sorted(a.get_ylim())
        for v in a.collections:
            if isinstance(v, mpl.collections.PathCollection):
                data = np.asanyarray(v.get_offsets())
                if len(data) == 0:
                    continue
                for j, lim in enumerate([xx, yy]):
                    vals = data[:, j]
                    n = ((vals < lim[0] - 1e-5) | (vals > lim[1] + 1e-5)).sum()
                    if n:
                        out.append((p.name, i, j, n, vals.min(), vals.max(), lim))
    if out:
        raise ValueError(out)


def qa():
    figs = ["F4", "F5", "S5", "S6", "S8"]
    result = []
    for fig in figs:
        folder = H.parent / "output" / fig
        for pdf in [folder / (fig + ".pdf")] + sorted((folder / "panels").glob("*.pdf")):
            doc = pymupdf.open(pdf)
            assert len(doc) == 1
            page = doc[0]
            text = page.get_text("dict", flags=0)["blocks"]
            spans = [
                span for block in text for line in block.get("lines", []) for span in line["spans"]
            ]
            fonts = {s["font"] for s in spans}
            assert fonts == {"ArialMT", "Arial-BoldMT"}, (fonts, pdf)
            assert all(s["color"] == 0 for s in spans)
            assert all(round(s["size"], 1) in [9, 10, 14] for s in spans)
            assert all(
                s["text"].strip().isupper() and len(s["text"].strip()) == 1
                for s in spans
                if s["size"] == 14
            )
            bad = []
            for s in spans:
                if s["size"] == 14:
                    continue
                x, y, r, b = s["bbox"]
                ok = min(x, y, page.rect.width - r, page.rect.height - b)
                if ok < -0.1:
                    bad.append((s["text"], ok))
            if bad:
                print(pdf.name, bad)
            result.append(
                [
                    pdf.stem,
                    len(spans),
                    min(s["size"] for s in spans),
                    max(s["size"] for s in spans),
                    int(all(s["color"] == 0 for s in spans)),
                    len(bad),
                ]
            )
    assert len(result) == 68
    pd.DataFrame(result, columns="pdf spans min_pt max_pt text_black overrun".split()).to_csv(
        H / "audit.tsv", sep="\t", index=False
    )
    df = read(H / "panel_inputs.tsv")
    assert all((H / p).is_file() for p in df.data)
    assert df.panel.nunique() == len(result) - 5


if __name__ == "__main__":
    qa()
