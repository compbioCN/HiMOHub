"""Validate every listed NPZ header and counts. Recheck numeric columns for one file per project."""

from ingest import *
import zipfile
from numpy.lib import format as fmt


def validate():
    d = json.loads((here / "intake.json").read_text())
    m = json.loads((here / "download_map.json").read_text())
    metadata = pd.read_table(here / "metrics.tsv")
    assert set(m) == set(metadata.key)
    assert sum(map(len, d.values())) == len(m)
    assert metadata.file_id.is_unique and metadata.key.is_unique
    details = []
    for project, groups in d.items():
        for j, r in enumerate(groups):
            key = r["key"]
            assert project == str(r["idx"]) and m[key] == "detail/" + key + ".npz"
            nf, ncol = r["features"], r["columns"]
            file = here / m[key]
            with zipfile.ZipFile(file) as z:
                for member in z.infolist():
                    with z.open(member) as g:
                        v = fmt.read_magic(g)
                        assert v in ((1, 0), (2, 0))
                        shape, _, dt = (
                            fmt.read_array_header_1_0 if v == (1, 0) else fmt.read_array_header_2_0
                        )(g)
                        assert (
                            shape == (nf,)
                            and not dt.hasobject
                            and member.file_size == g.tell() + nf * dt.itemsize
                        ), key
                        assert (
                            dt.kind == "U" if member.filename == "feature.npy" else dt.kind in "ifu"
                        )
            with np.load(file, allow_pickle=False) as item:
                n = item["n"]
                assert int(n.sum()) == r["observed"] and n.min() >= 1 and n.max() <= ncol, key
                if j == 0:
                    y = item["mean"]
                    low = item["minimum"]
                    high = item["maximum"]
                    sd = item["sd_population"]
                    assert np.isfinite(y).all() and np.isfinite(sd).all() and (sd >= 0).all(), key
                    assert ((low <= y) | np.isclose(low, y)).all() and (
                        (high >= y) | np.isclose(high, y)
                    ).all(), key
            details.append(
                dict(
                    idx=r["idx"],
                    key=key,
                    feature_rows=nf,
                    header_and_counts="pass",
                    numeric_ranges="pass" if j == 0 else "",
                )
            )
    pd.DataFrame(details).to_csv(here / "validation.tsv", index=False, sep="\t")
    print("Verified", len(details), "containers and", len(d), "project-level range checks.")


if __name__ == "__main__":
    validate()
