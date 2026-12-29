from pathlib import Path
import sys, os

here = Path(__file__).resolve().parent
sys.path.append(str(here.parent / "inventory"))
from common import *

here = Path(__file__).resolve().parent
os.chdir(here)
exclude = set(key("../cells/shards.tsv")) | set(key("../expanded_cells/index.tsv"))
projects = {
    j["project"]
    for j in read("../inventory/jobs.tsv")
    if j["role"] == "modeled" and j["source_batch"] in ("geo", "extra", "shared_controls")
}
inputs = list(read("../inventory/files.tsv.gz"))
a = [
    x
    for x in inputs
    if x["file_id"] not in exclude
    and x["reference_hint"] != "mouse"
    and set(x["project"].split("|")) & projects
    and x["format"] in ("mtx", "10x_h5")
]
if __name__ == "__main__":
    print(
        len(projects),
        len(a),
        len({p for x in a for p in x["project"].split("|")}),
        sum(int(x["bytes"]) for x in a) / 1e9,
    )
    print(Counter((x["format"], x["mtx_check"], x["features"], x["reference_hint"]) for x in a))
    print(
        "barcodes",
        sum(
            int(
                (
                    mtx.get(x["file_id"], {}).get("matrix_cols")
                    or h5.get(x["file_id"], {}).get("n_obs")
                    or 0
                )
            )
            for x in a
        ),
    )
    print("missing", sorted(projects - {p for x in a for p in x["project"].split("|")}))
    g = group(a, "project")
    for k, arr in sorted(g.items()):
        print(
            k[:32],
            len(arr),
            arr[0]["name"][:55],
            sum(
                int(
                    mtx.get(x["file_id"], {}).get("matrix_cols")
                    or h5.get(x["file_id"], {}).get("n_obs")
                    or 0
                )
                for x in arr
            ),
        )
