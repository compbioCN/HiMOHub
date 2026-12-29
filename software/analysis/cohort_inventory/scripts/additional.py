"""Use already fitted reference for other 10x matrices with accession-level arm assignments unavailable."""

from states import *
import assign as clf, transfer as tf
from concurrent.futures import ProcessPoolExecutor

out = Path("additional_labels")
out.mkdir(exist_ok=True)
clf.src = Path("additional_cells")
clf.dest = out
tf.fdir = out
tf.src = clf.src
if __name__ == "__main__":
    assert panel == [x["gene"] for x in read(clf.src / "panel.tsv")]
    tf.calibration()
    rows = list(read(clf.src / "index.tsv"))
    assert not {r["file_id"] for r in rows} & {
        r["file_id"] for r in read("expanded_cells/index.tsv")
    }
    with ProcessPoolExecutor(7) as e:
        b = list(itertools.chain.from_iterable(e.map(clf.apply_shard, rows, chunksize=4)))
        c = list(itertools.chain.from_iterable(e.map(tf.job, rows, chunksize=4)))
    save(out / "labels.tsv", b)
    save(out / "projection.tsv.gz", c)
    print(
        len(rows),
        sum(r["cells"] for r in b),
        sum(r["cells"] for r in b if r["lineage"] != "Unassigned"),
        sum(r["cells"] for r in c if r["state"] != "Unassigned"),
    )
