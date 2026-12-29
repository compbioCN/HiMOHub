"""Build a read-only, symbol-sorted range index over public S392 and S396 comparisons."""

from pathlib import Path
import hashlib, json, numpy as np, sys

D = Path(__file__).resolve().parent
sys.path[:0] = [str(D.parent)]
import pairarray392, long396, arrayalias387
from collections import Counter

# No model fitting. Preserve all float64 values, including finite zeros.
scope = {
    1031: "SSc · Forearm",
    1104: "Sepsis",
    1203: "Multiple sclerosis",
    1321: "Psoriasis / eczema",
    1354: "RA · T cells",
    1486: "pSS · CD8",
    1491: "pSS · CD4",
    1039: "SLE · Blood",
    1445: "sJIA · Blood",
    837: "Crohn’s disease · Ileum",
}
panels = []
offset = 0
genes = set()
with (D / "values.bin").open("wb") as f:
    for mod in (pairarray392, long396):
        for md in mod.options():
            key = md["key"]
            names, index, x = mod._matrix(key)
            print(md["idx"], len(names), len(md["comparisons"]))
            genes.update(index)
            panel = {
                k: md[k] for k in ("key", "project", "idx", "example", "source_url", "platform")
            }
            panel.update(scope=scope[md["idx"]], offset=offset, names=names, plans=[])
            panels.append(panel)
            data = np.empty((len(names), len(md["comparisons"]), 6), dtype="<f8")
            for i, v in enumerate(md["comparisons"]):
                code = v["code"]
                raw, plan = mod._pick(dict(key=key, code=code))
                data[:, i, :5] = mod._results(key, code)
                data[:, i, 5] = mod._n(x, plan)
                keep = {
                    k: v[k]
                    for k in (
                        "code",
                        "first_label",
                        "second_label",
                        "population",
                        "method",
                        "scale",
                        "paired",
                        "tested",
                        "original",
                        "kind",
                    )
                }
                assert keep["tested"] == len(names)
                panel["plans"].append(keep)
            data.tofile(f)
            offset += data.nbytes
assert offset == 1482396 * 6 * 8
(D / "meta.json").write_text(json.dumps(panels, separators=(",", ":")))
digests = [hashlib.sha256((D / k).read_bytes()).hexdigest() for k in ("meta.json", "values.bin")]
(D / "digest.py").write_text("SHA = " + repr(digests) + "\n")
print("symbols", len(genes), "alias overlap", sorted(genes & arrayalias387.KEYS)[:18])
