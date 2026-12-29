"""A bounded, order-preserving lookup of the original section-wide tests."""

from pathlib import Path
import numpy as np, re
from urllib.parse import parse_qs

D = Path(__file__).resolve().parent
ROOT = D.parents[1]


def query(sp, d, common=None):
    if set(d) != {"view", "id", "genes"} or d.get("view") != "panel322":
        raise ValueError("Choose one section and one list of genes.")
    p, m = sp.get_id(d)
    names = d["genes"].split(",")
    if len(names) > 24 or any(
        not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}", g) for g in names
    ):
        raise ValueError("Enter 1 to 24 gene symbols.")
    names = list(dict.fromkeys(g.upper() for g in names))
    labels, ids = common if common is not None else sp.features(m["id"])
    out = []
    with np.load(p / "svg.npz") as a:
        ix, freq, I, pval, qval = (a[k] for k in ("index", "freq", "I", "p", "q"))
    if len(ix) != m["svg"] or len(labels) != m["genes"]:
        raise ValueError("Refresh the section.")
    for symbol in names:
        j = ids.get(symbol)
        row = dict(
            gene=symbol, status="Not in panel", positive=None, position=None, I=None, p=None, q=None
        )
        if j is not None:
            row["gene"] = str(labels[j])
            idx = np.flatnonzero(ix == j)
            if len(idx):
                k = int(idx[0])
                row.update(
                    status="Tested",
                    position=k + 1,
                    positive=int(freq[k]),
                    I=round(float(I[k]), 7),
                    p=max(1e-300, float(pval[k])),
                    q=max(1e-300, float(qval[k])),
                )
            else:
                row.update(
                    status="Not tested", positive=int(np.count_nonzero(sp.val(p, m["n"], j)))
                )
        out.append(row)
    return dict(
        id=m["id"], project=m["project"], n=m["n"], unit=m["unit"], tested=m["svg"], rows=out
    )


def reply(sp, raw):
    params = parse_qs(raw, max_num_fields=4, keep_blank_values=True)
    if any(len(v) != 1 for v in params.values()):
        raise ValueError("Choose one section and one list of genes.")
    return query(sp, {k: v[0] for k, v in params.items()})


def server_patch(src, once):
    anchor = "     if d.get('view')=='across253':"
    return once(
        src,
        anchor,
        """     if d.get('view')=='panel322':
      import panel322
      return self.js(panel322.reply(sp,u.query))
"""
        + anchor,
    )


def js(s):
    hook = "      $('search').onsubmit=e=>"
    assert s.count(hook) == 1 and s.count(" async function show(){") == 1
    s = s.replace(hook, "      panel322(n,id)\n" + hook)
    return s.replace(
        " async function show(){", (D / "panel.js").read_text() + " async function show(){"
    )


def build(out, s=None):
    if s is None:
        s = (ROOT / "HiMOHub_step318/public/spatial30.js").read_text()
    out = Path(out)
    (out / "spatial30.js").write_text(js(s))
    (out / "spatial30.css").write_text(
        (ROOT / "HiMOHub_step224/public/spatial30.css").read_text()
        + "\n"
        + (D / "panel.css").read_text()
    )
