from clean import *
import numpy as np


def verify_area(a, b, flags, mag=2):
    m = fitz.Matrix(mag, mag)

    def pix(p):
        px = p.get_pixmap(matrix=m, annots=False)
        return np.frombuffer(px.samples, dtype=np.uint8).reshape((px.height, px.width, 3))

    mask = np.any(pix(a) != pix(b), axis=-1)
    num = int(mask.sum())
    if flags:
        assert num > 0, a.number
    for c, wd, *bounds in flags:
        r = ((fitz.Rect(bounds) + (-1.25, -1.25, 1.25, 1.25)) * m).irect
        mask[max(0, r.y0) : r.y1, max(0, r.x0) : r.x1] = False
    if mask.any():
        y, x = np.where(mask)
        raise RuntimeError(
            (
                a.number,
                "pixels outside reviewed strokes",
                len(y),
                x.min(),
                y.min(),
                x.max(),
                y.max(),
            )
        )
    return num


def compare(a, b):
    assert not b.is_repaired
    assert len(a) == len(b) and a.get_toc() == b.get_toc()
    for x, y in zip(a, b):
        assert (
            x.get_text() == y.get_text() and x.rect == y.rect and x.get_fonts() == y.get_fonts()
        ), x.number
        assert x.get_links() == y.get_links() and x.get_images() == y.get_images()
        assert [z.info for z in x.annots()] == [z.info for z in y.annots()]


def modify(file, to, layout, check=False):
    doc = fitz.open(file)
    changes = {}
    for n, k in layout.items():
        if n in pages:
            p = doc[k - 1]
            changes[n] = patch(p, n)
    to.parent.mkdir(exist_ok=True, parents=True)
    if not changes:
        shutil.copyfile(file, to)
    else:
        doc.save(to, garbage=0, deflate=True, no_new_id=1)
    doc.close()
    with fitz.open(file) as base, fitz.open(to) as result:
        compare(base, result)
        for n, k in layout.items():
            if n in pages or check:
                verify_area(base[k - 1], result[k - 1], changes.get(n, []), 2 if check else 1.25)
    return changes


def main():
    """Rebuild the 53 pre-assembly figures in a separate output tree."""
    import argparse

    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument(
        "masters",
        type=Path,
        help="Input directory with Figures, Extended_Data and Supplementary_Figures subdirectories.",
    )
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.resolve() == args.masters.resolve():
        raise ValueError("Use a separate output directory.")
    check_fonts()
    manifest = Path(__file__).resolve().parents[2] / "legacy_figures.tsv"
    with manifest.open(encoding="utf-8") as fh:
        records = {r["key"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for n in allpages:
        file = args.masters / rel(n)
        if hashlib.sha256(file.read_bytes()).hexdigest() != records[file.stem]["master_sha256"]:
            raise ValueError(
                f"{file.name} differs from the reviewed master. Stroke indices are specific to these files."
            )
    count = 0
    for n in allpages:
        file = args.masters / rel(n)
        count += len(modify(file, args.output / rel(n), {n: 1}, True).get(n, []))
    print(f"Verified {len(allpages)} figures and removed {count} reviewed layout strokes.")


if __name__ == "__main__":
    main()
