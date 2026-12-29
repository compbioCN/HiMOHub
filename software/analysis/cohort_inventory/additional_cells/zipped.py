"""One physical zip, virtual columns defined via the selected SDRF entries in their metadata order."""

from extract_new import *
import zipfile
from scipy.sparse import vstack

Pr = "DDBJ GEA/E-GEAD-872"
(x,) = [r for r in inputs if r["project"] == Pr and r["format"] == "zip"]
f = x["file_id"]
(sr,) = [r for r in inputs if r["project"] == Pr and r["name"].endswith(".sdrf.txt")]


def selected(_):
    parts = []
    measures = defaultdict(list)
    count = 0
    offsets = []
    masks = []
    with zipfile.ZipFile(manifest[f]["path"]) as z:
        with tempfile.TemporaryDirectory(dir=here) as d:
            p = Path(d) / "selected.h5"
            tag = "virtual_member"
            manifest[tag] = dict(path=str(p))
            for j, r in enumerate(read(manifest[sr["file_id"]]["path"])):
                name = r["Derived Array Data File"]
                if not name.endswith(".h5") or name in ("SSc1_onset.h5", "SSc1_after.h5"):
                    continue
                assert r["Characteristics[tissue]"] == "PBMC" and z.getinfo(name).file_size < 2e9
                p.write_bytes(z.read(name))
                with base.h5py.File(p, "r", locking=False) as h:
                    n = int(h["matrix/shape"][1])
                data, mapped, info = orig(tag)
                info["source_column"] += count
                offsets.append(
                    dict(
                        file_id=f,
                        sdrf_row=j,
                        start_column=count,
                        stop_exclusive=count + n,
                        retained=data.shape[0],
                    )
                )
                for k, v in info.items():
                    measures[k].append(v)
                count += n
                parts.append(data)
                masks.append(mapped)
    assert len(parts) == 27 and np.all(np.stack(masks) == masks[0])
    save("member_offsets.tsv", offsets)
    h5[f] = dict(n_obs=count)
    return (
        vstack(parts, format="csr"),
        masks[0],
        {k: np.concatenate(v) for k, v in measures.items()},
    )


if __name__ == "__main__":
    orig = base.h5
    base.h5 = selected
    if Path("member_offsets.tsv").exists():
        h5[f] = dict(n_obs=list(read("member_offsets.tsv"))[-1]["stop_exclusive"])
    ans = proc(x)
    if ans["status"] == "ok":
        ans["format"] = "h5_zip"
    else:
        print(ans)
    Path("zipped.jsonl").write_text(json.dumps(ans) + "\n")
