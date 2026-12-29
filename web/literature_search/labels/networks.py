"""Re-render the project network reports with the same results, groups, order and colors."""

from pathlib import Path
import sys, json, re, multiprocessing as mp, os

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "cross_tissue/static"))
import build_palette
from collections import Counter

build_palette.C = HERE.parent


def captions(i, raw, counts):
    d = json.loads((ROOT / f"cluster_annotations/by_study/{i}.json").read_text())
    rows = d["clusters"]
    assert raw == [r["label"] for r in rows] and list(counts) == [r["n"] for r in rows]
    pairs = Counter((r["atlas"], r["n"]) for r in rows)
    out = []
    for r in rows:
        extra = " · " + r["top_markers"].split("|")[0] if pairs[r["atlas"], r["n"]] > 1 else ""
        out.append(f"{r['atlas']}{extra} ({r['n']:,})")
    assert len(set(out)) == len(raw)
    return out


mod = build_palette.script(
    "extra31/plots31.py",
    {
        "f=D/str(i);o=": "f=CACHE/'extra31'/str(i);f.mkdir(exist_ok=True,parents=True);o=",
        "[.10,.36,.66]": "[39/255,109/255,159/255]",
        "[.78,.2,.12]": "[224/255,95/255,72/255]",
        ".99*(1-t)": "1.*(1-t)",
        "labels=meta['labels'];": "labels=captions(i,meta['labels'],meta['n']) if k=='local' else meta['labels'];",
        "fonts={span": "assert not re.search(r'\\bL\\d+ · ',page.get_text())\n   fonts={span",
    },
)
mod.update(captions=captions, re=re)


def work(i):
    old = ROOT / f"cross_tissue/static/cache/extra31/{i}/sheets.json"
    mod["build"](i)
    new = HERE.parent / f"extra31/{i}/sheets.json"
    assert json.loads(old.read_text()) == json.loads(new.read_text())
    return (i, json.loads(new.read_text())[-1][-1])


if __name__ == "__main__":
    os.umask(0o077)
    ids = list(map(int, sys.argv[1:])) if len(sys.argv) > 1 else list(range(260))
    with mp.get_context("fork").Pool(min(4, len(ids))) as pool:
        total = 0
        for i, size in pool.imap_unordered(work, ids):
            print(i, size, flush=True)
            total += size
    if len(set(ids)) == 260:
        (HERE.parent / "extra31" / "ready.json").write_text(
            json.dumps(dict(projects=len(ids), pages=total)) + "\n"
        )
